# The magnetic sieve study

The study that AEGIS-MHD was first built for asks whether a spatially striped magnetic field can suppress
("lock") the Richtmyer-Meshkov instability (RMI) of a shocked density interface while channelling the flow
through the weak-field gaps. The write-up, including the grid-convergence study and its limits, is in
[`paper/`](../paper) (`magnetic_sieve.docx`, built by `paper/make_paper.py`); two earlier reports are in
[`docs/reports/`](reports).

## Result

- **A uniform shock-parallel field locks the interface**, in line with earlier work on magnetised RMI.
- **Striped fields roughen the interface** in proportion to their bar/gap contrast: the stripe-scale mode grows
  as $a_8 \approx 0.027\,\Delta P_B$, converged over three resolutions.
- **Why:** a shock-parallel field is not compressed by the shock while the gas is, so a striped field that is in
  pressure balance upstream produces a steady field-aligned shear downstream. Magnetic tension does not resist
  this shear, and it deforms the interface at the stripe scale. Suppression and collimation therefore work
  against each other in this regime.
- **Phase alignment:** aligning the stripe phase with the interface ripple produces a predictable zero crossing
  of the RMI mode, but not a lock.
- **3D:** at the Lundquist number this grid resolves ($S \approx 75$), the field-aligned shear layers neither tear
  nor break down.
- **Retracted:** an earlier "10% contrast" lock threshold did not survive the convergence study. It was measured
  against hydrodynamic enstrophy, which keeps growing with resolution.

## Reproducing it

```
cd experiments
python sweeps.py C                 # one sweep, results in data/exp_C.npz
python sweeps.py all               # sweeps A-H, about 2.7 h
python interface_spectrum.py       # RMI mode vs stripe mode
python enstrophy_location.py       # mixing-layer vs window enstrophy
python initial_conditions.py       # t = 0 fields (Fig. 1, 5)
python equilibrium_convergence.py  # upstream residual vs resolution (Fig. 2a)
python convergence_lock.py         # lock boundary at 2x and 4x resolution
python 3d_tearing_sweep.py         # 3D proof of concept, ~20 min (--quick: 2 min)
python 3d_tearing_sweep2.py        # resistive 3D, seed scan + resolution check, ~50 min
python ../paper/make_figures.py
python ../paper/make_paper.py
```

Saved results are in `experiments/data/`; the paper figures are generated from them.

| sweep | question |
|---|---|
| A | small ripple, long domain: field-free-gap stripes vs hydro |
| B | uniform-temperature closure and a uniform-field control |
| C | gap-fraction sweep at $B_0$ = 4 and 6 |
| D | weakest locking uniform field; weak-modulation stripes |
| E | stripe/ripple wavenumber ratio and phase at $B_0$ = 6 |
| F | phase-aligned stripes at 20% and 30% modulation |
| G | resolution check (ny = 100 vs 200) |
| H | figure set: spectrum, enstrophy location, energy budget |

A single case from the command line:

```
python main.py --case striped --B0 3.5 --gap-fraction 0.9 --compare-hydro
```

`--case` runs a 12 × 2 domain to t = 0.8 and writes figures and 61-frame GIFs to `rmi_output_gpu/`.

## Limits of the study

- Pressure balance of the striped field holds exactly in the initial data, but only to second order in the
  discrete scheme.
- Shock-parallel stripes are restricted to the fast-shock regime, $B_0 < 6.55\sqrt{\bar p}$ at Mach 10;
  switch-on shocks are not modelled.
- Most sweeps use one resolution and one realisation. The lock boundary was rechecked at 2x and 4x resolution
  (`experiments/convergence_lock.py`): interface roughness converges, but the mixing-layer enstrophy of the
  hydrodynamic reference does not (there is no physical viscosity), so enstrophy ratios against hydro are not
  grid-converged.
- The legacy campaign in `main.py --campaign` uses locking criteria (window enstrophy, raw gap/bar momentum) that
  this study found unreliable for MHD. It is kept for reference and should not be run as is.
- The study's scripts pin the cell-centred GLM divergence cleaning (`div_b="glm"`) they were run with, so their
  results reproduce; new work should use constrained transport, the default.
