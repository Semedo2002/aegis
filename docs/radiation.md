# Radiation transport

Optically thin bremsstrahlung is in [physics.md](physics.md#optically-thin-radiation). This page covers
diffusion radiation: grey and multigroup flux-limited diffusion (FLD), their multigrid preconditioner, and the
neural-operator predictor that was tried for the multigroup solve. Where the opacities come from is in
[materials.md](materials.md).

## Grey flux-limited diffusion radiation

`fld=True` (`units.fld_kwargs`) adds a radiation energy density $E_r$:

```math
\partial_t E_r + \nabla\cdot(\mathbf{v}E_r) = \nabla\cdot(D\,\nabla E_r) + c\rho\kappa_P\left(aT^4 - E_r\right),
\qquad D = \frac{c\,\lambda(R)}{\rho\kappa_R},
```

with the Levermore-Pomraning limiter $\lambda(R)$ evaluated on each face, and power-law Planck and Rosseland
opacities (a free-free preset, or your own; tables are covered in [materials.md](materials.md)).

- **Step:** advect $E_r$ with the gas, then solve the stiff part by backward Euler with the emission linearised,
  the gas temperature eliminated, and the limiter re-evaluated over a few Picard passes.
- **Solver:** the symmetric system (volume weighted, so also in r-z) goes to a matrix-free conjugate-gradient
  solver on the GPU, preconditioned by Jacobi or, with `fld_precond="mg"`, a geometric multigrid V-cycle
  ([below](#multigrid-preconditioner-for-the-radiation-solves)).
- **Conservation:** the final update is written in face-flux form from the solution, so gas + radiation energy
  is conserved to round-off whatever the solver residual.
- **Scope:** 2D, r-z and 3D. Radiation pressure is left out (fine while $E_r/3 \ll p$), and FLD couples to a
  single gas temperature (not with `two_temp`).

## Multigrid preconditioner for the radiation solves

`fld_precond="mg"` replaces the Jacobi (grey) or block-Jacobi (multigroup) preconditioner by a geometric
multigrid V-cycle (`aegis/radiation_gmg.py`), on the GPU arrays:

- **Hierarchy:** cell-centred, 2:1 coarsening along every axis that is even and at least 4 cells long. Coarse
  operators are rediscretised: volumes and the multigroup coupling vectors summed, face conductances summed across
  the face and halved along a coarsened axis.
- **Transfers:** restriction sums over the children, and prolongation (its transpose) copies the correction back.
- **Smoothing:** red-black Gauss-Seidel on the cell blocks, each group block inverted exactly by Sherman-Morrison,
  2 pre- and 2 post-sweeps in mirrored order. The V-cycle is symmetric, so it also preconditions the grey CG.
- **Default:** Jacobi stays the default.

Measured on a stiff case ($D\,\Delta t/\Delta x^2 \approx$ 20-80, three steps):

| | 64² | 128² | 256² |
|---|---|---|---|
| grey, Jacobi iterations | 1962 | 3960 | 8010 |
| grey, multigrid iterations | 70 | 71 | 71 |
| 6-group Kramers, block-Jacobi iterations | 2401 | 5096 | 10985 |
| 6-group Kramers, multigrid iterations | 85 | 103 | 122 |
| grey, wall-time speed-up over Jacobi (P1000, idle) | 0.6x | 0.8x | 1.4x |
| 6 groups, wall-time speed-up | 1.6x | 2.5x | 3.6x |

- Multigrid iterations stay flat with $N$ ($O(N)$ work).
- The two solutions differ by $7\times10^{-10}$ to $10^{-9}$ (grey) and $3\times10^{-9}$ to $2\times10^{-7}$
  (6 groups, growing with the grid; the solver tolerance is on the residual, $10^{-10}$). Energy stays at
  round-off, since the conservative update is unchanged.
- The V-cycle launches many small kernels, so it pays off with size. The wall-clock gains are short of 5-10x at
  these sizes; the iteration gain (28-113x) would show fully only on larger grids or with fused kernels.

## Multigroup radiation diffusion

`fld_groups > 0` splits the FLD radiation into photon groups $g$ (`aegis/radiation_multigroup.py`):

```math
\partial_t E_g + \nabla\cdot(\mathbf{v}E_g) = \nabla\cdot(D_g\nabla E_g) + c\rho\kappa_{P,g}\left(aT^4 b_g(T) - E_g\right),
\qquad D_g = \frac{c\,\lambda(R_g)}{\rho\kappa_{R,g}}.
```

- **Groups:** bands of photon energy in code temperature units (`fld_group_edges`, or log-spaced between
  `fld_group_emin` and `fld_group_emax`). The first starts at 0 and the last runs to infinity, so the Planck
  fractions $b_g$ sum to 1.
- **Group opacities (Planck and Rosseland means):**
  - `grey`: the power laws in every group;
  - `kramers`: a free-free $\nu^{-3}(1 - e^{-x})$ shape scaled to the grey Planck mean, times
    $1 +$ `fld_edge_jump` above a photo-ionization edge at `fld_edge`, with group means by quadrature;
  - a table (`fld_mg_table`), for example a bundled TOPS table (see [materials.md](materials.md)), or
    `python tools/generate_sesame.py --groups 10 100 1000`, which writes $\kappa_{R,g}, \kappa_{P,g}$ from the
    generator's free-free, screened-hydrogenic bound-free and Thomson model (bound-free edges included, no
    lines).
- **Implicit step:** backward Euler with $aT^4 b_g$ linearised and the gas temperature eliminated. This couples
  the groups per cell through one rank-one term, so the system is solved by BiCGStab on the GPU, preconditioned
  with each cell's exact group-block inverse (Sherman-Morrison).
- **Conservation:** the update is written in face-flux form plus the exchange the gas receives back, so gas +
  radiation energy is conserved to round-off.
- **Checks (`--test multigroup`):**
  - one group equals grey FLD;
  - grey groups sum to grey FLD in the thick limit;
  - Kramers groups with an edge relax to the Planck spectrum;
  - decoupled groups diffuse with their own $D_g$ over three decades;
  - a solver run with an Al group table conserves energy.
- **Scope:** 2D (Cartesian, r-z) and 3D; not under AMR (grey FLD is).

## Neural-operator predictor for the multigroup solve

`aegis/ml/fno_subgrid.py` is a small Fourier neural operator (FNO) that runs inside the time step as a
predictor for the implicit multigroup radiation solve:

- **Model:** lift, then $L$ Fourier layers (lowest modes mixed by learned complex weights, plus a 1x1 path, GELU),
  then a projection. The truncated transforms are cosine / sine matrix products, so the model runs on CuPy or
  NumPy at any resolution. It is trained with the reverse-mode tape of `aegis/autodiff.py`, with no ML framework.
  GPU matrix products need cuBLAS (`pip install aegis-mhd[fno]`).
- **Use:** with `fld_fno_model`, `radiation_multigroup.step` asks the model for $E^{n+1}$ of every group before the
  Krylov solve. The guard is the relative residual of that linear system:
  - at or below `fld_fno_tol`, the prediction is accepted and the first Picard pass skips BiCGStab;
  - otherwise BiCGStab runs, from the prediction only if its residual is under half that of $E^n$.
  Either way the step ends with the conservative face-flux + exchange update built from the solution, so gas +
  radiation energy stays at round-off whatever the network predicts.
- **Training:** `tools/train_fno_radiation.py` generates data with the exact solver, trains, and benchmarks:
  - data: random smooth $T$, $\rho$, $E_g$ fields on 32², 6 Kramers groups with an edge;
  - training: 720 samples, 150 epochs, ~54 min on a P1000.
- **Measured result (`results/fno/radiation_fno_report.json`), negative:**
  - validation loss 0.16 (normalised MSE) against 0.018 on the training set;
  - the predictor's linear-system residual is worse than $E^n$'s (median 3.1 against 0.26), because the system is
    stiff ($D\,\Delta t/\Delta x^2 \approx 20$) and a 1% field error is amplified by the operator;
  - so it is never accepted, the solve starts from $E^n$, and the iteration count (219 per step) is unchanged;
  - inference costs 64 ms against 6.6 s for an exact solve, so the speed-up would only appear for a predictor
    accurate to about $10^{-5}$.
  The engine and the guard work (`--test fno`), but this predictor does not pay off. A better preconditioner
  (multigrid) is the more promising route for this solve.
- A learned sub-grid stress closure built on the same FNO is described in [ml.md](ml.md).
