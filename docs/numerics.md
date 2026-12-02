# Numerics and performance

Adaptive mesh refinement, the kinetic-fluid hybrid, native and multi-GPU stepping, and performance.

## Adaptive mesh refinement

`aegis/amr.py` is a two-level, block-structured AMR for the 2D Cartesian solver (Berger-Colella style):
ratio-r patches (each an `MHDSolver` on a sub-rectangle) take r sub-steps per coarse step, all patches
advancing stage by stage together. Ghost cells and faces come from touching patches (same stage) or from the
coarse level (limited linear in space, linear in time). At each synchronisation the coarse cells next to a
patch are refluxed with the fine fluxes, coarse faces next to a patch get the fine edge EMFs, coarse cells and
faces under a patch become fine averages, and on an edge shared by two patches the lower-index one owns the
faces and corners. Mass, momentum and energy are then conserved exactly and the face divergence stays at
round-off on both levels. The volume fraction is refluxed with both of its terms and prolongation uses one
limiter per cell for all variables, so a material interface at uniform pressure and velocity crosses
coarse-fine boundaries undisturbed (to 10⁻¹³). Patches are regridded from $|\nabla\rho|\,\Delta x/\rho$, pressure jumps,
interface curvature and field-line curvature flags (optionally inside a region mask), clustered into
rectangles that are split where poorly filled; new patches take the old fine data where they overlap old
ones, and their face fields come from one composite vector potential, so they are divergence-free and agree
on shared edges by construction.

Non-ideal terms are coupled across the levels with the same flux registers:
- resistive MHD: the eta J part of the corner EMF is in the EMF correction, and the resistive Poynting flux
  and the $B_z$ diffusion flux are refluxed;
- liner strength: the 2D deviatoric stress (S_xx, S_yy, S_xy and damage) is prolonged, restricted and
  time-interpolated into patch ghosts, and the stress fluxes of momentum and energy are refluxed;
- Braginskii conduction (RKL2) and grey FLD (backward Euler) are split steps: on a patch they conduct to ghost
  cells from the coarse level at the end of the sub-step, and return their time-integrated face fluxes. The
  RKL2 fluxes go through the same linear recursion as the energy, so the energy change is exactly their
  divergence. These are refluxed into the coarse energy, or into the coarse $E_r$, which is prolonged and
  restricted like U.

- the Hall term, anisotropic resistivity, Nernst and Ettingshausen terms: their corner EMFs are part of the
  corrected EMF, and their $B_z$ and energy face fluxes are refluxed;
- gyroviscous stresses: refluxed like the strength stresses;
- viscosity and ion conduction: split steps like conduction (ghost ring, time-integrated face fluxes);
- two-temperature: the electron entropy rides with the hydro fluxes, and an electron-energy register
  (electron conduction, Ettingshausen) puts the electron share of refluxed energy into the coarse electron
  entropy; without it that heat would land in the coarse cells' ions;
- optically thin radiation: local, with the coarse level not radiating under patches and `totals()` counting
  what every level radiated.

With patches that touch and move, mass, momentum and gas + radiation energy stay conserved to round-off for
every term; with the corresponding registers switched off the error is 10⁻⁷ to 10⁻³. Every 2D Cartesian module
now runs under AMR.

`examples/amr_implosion_demo.py` implodes the 2D magnetized liner (1% mode-6 ripple, 1 mm per code unit) to
t = 0.2 three ways: uniform 128² (15.6 um cells), uniform 512² (3.9 um) and AMR 128² + ratio-4 patches.
The AMR run resolves the instability fingers and spikes that the coarse run washes out (density error against
the 512² run 0.40 vs 0.62 for the coarse run; core radius 0.326 between coarse 0.272 and fine 0.365), using
44% of the fine cells on average with up to about 20 patches, energy to 7×10⁻¹⁴ and ∇·B at round-off, in 232 s against
273 s for the uniform 512² run on a Quadro P1000.

Launch overhead: the coarse step, a fine sub-step of every patch together (three RK stages, the flux registers and
the post-step) and the synchronisation are each recorded once as a CUDA graph and replayed until the next regrid
(dt and the ghost time-interpolation weights are device scalars, ghost frames sit in persistent buffers, the
registers accumulate in place, and a regrid that returns the same boxes keeps the patches). Prolongation is one
kernel, and so are the ghost-ring fill and the register updates. The replay matches the eager code bit for bit.
Before this the patches stepped stage by stage from Python and the same AMR run took 3270 s.
`examples/amr_localized_benchmark.py` times localized problems against the uniform fine grid:

| problem | fine cells | AMR | uniform fine | density L1 vs fine (coarse / AMR) |
|---|---|---|---|---|
| Mach-3 shock on a dense bubble, 256 x 128 + ratio 4 vs 1024 x 512 | 8% | 217 s | 371 s | 0.032 / 0.020 |
| liner implosion, refining only the fuel, 128² + ratio 4 vs 512² | 8% | 69 s | 111 s | 0.53 / 0.41 |
| liner implosion, refining liner, shocks and core (above) | 44% | 232 s | 273 s | 0.62 / 0.40 |

The remaining cost per fine cell is still about twice a uniform grid's (each patch is its own set of kernels:
with tens of patches the graph holds tens of thousands of small nodes), so AMR pays off when the refined region
is a modest fraction of the domain.

![AMR implosion](../results/amr_implosion/amr_implosion.png)

## Adaptive kinetic-fluid hybrid (particles where MHD breaks down)

`pic=True` lets cells switch from fluid MHD to particle ions where the continuum description fails
(`aegis/hybrid_pic.py`, 2D Cartesian, gamma = 5/3):
- **Classification (every step, on the GPU):** local Knudsen number $\mathrm{Kn} = \lambda/L$, with
  $\lambda$ = `pic_mfp0` $\cdot\,\theta^2/\rho$ and $L$ the density / pressure gradient length. A cell turns kinetic when
  $\mathrm{Kn}$ > `pic_kn_on` or the ion Larmor radius $r_L$ = `pic_di` $\cdot\sqrt{\theta}/|B|$ exceeds `pic_rl_on` cells. It
  returns to the fluid when both fall below `pic_hysteresis` times their thresholds.
- **Conversion:** a new kinetic cell gets `pic_ppc` particles sampled from a drifting Maxwellian, with the
  cell's mass, momentum and thermal energy matched exactly. A cell returning to the fluid keeps the particle
  moments as its state.
- **Kinetic step (a split step after the MHD stages):**
  - particles move with the Boris pusher in B and E = -u x B (q/m = 1 / `pic_di`), bilinear in the cell-centred
    fields;
  - those that leave the kinetic region are dropped, and sparse cells are resampled;
  - their NGP moments replace $\rho$, $\rho u$ and $E - B^2/2$ in the kinetic cells; B is untouched (CT, ∇·B at
    round-off);
  - an extra time-step limit keeps Omega_i dt ≤ 0.5.
- **Conservation:**
  - cells on the edge of the kinetic region, which exchange HLLD fluxes with the fluid, are matched cell by cell
    to the conservative fluid step;
  - every connected interior region is matched as a whole (weight scale, velocity shift, peculiar-velocity
    scale), and the round-off of the particle sums is put back through ordered device sums;
  - so mass, momentum and total energy equal those of the conservative fluid step to round-off, while inside a
    region the particles decide where mass, momentum and heat go.
- **Model limits:**
  - the particles carry the whole thermal energy (cold-electron hybrid);
  - E has no Hall or electron-pressure term;
  - the fluid sees only the particles' scalar pressure;
  - a kinetic region needs to be a few cells wide to matter, because its edge cells follow the fluid.

## Native timestep bridge

`aegis/bridge.py` and `src/aegis_core.cpp` (pybind11; `python tools/build_core.py`) run solver steps in native code with
the GIL released. The kernels are the solver's own HLLD, MUSCL and CT, captured as CUDA graphs through CuPy, and the
extension replays them from raw handles and `.data.ptr` device pointers:
- **`NativeStepper(solver).advance(n, dt)`:** n whole steps of one graph (RK stages, split-step physics, boundary
  refresh), bit-identical to the Python step for:
  - 2D Cartesian and r-z, and the 3D solver in Cartesian and cylindrical (r, θ, z) geometry;
  - resistivity, Hall and anisotropic resistivity (in the RK stages), optically thin radiation, and conduction and
    viscosity (RKL2 super-time-steps).
  RKL2 picks its stage count from the largest diffusivity, a device value a graph cannot read. So the stepper plans the
  counts on the host before each batch, on a copy of the state at dt times a margin (default 1.5), and recaptures the
  graph when a batch needs more. With a planned count that differs from the Python step's own per-step choice, results
  differ at the RKL2 truncation level (3×10⁻³ on a stiff test), with energy still at round-off. Steps that need the host
  inside them (FLD's iterative solve, kinetic particles) are refused with the reason.
- **`OverlapStepper(solver, comm).advance(n, dt)`:** on a slab subdomain, each RK stage runs as:
  - stream 1: boundary strips, then pack and stage them to the host;
  - non-blocking MPI of the layers, from native code;
  - stream 2: the interior, which reads no ghost cell, while the exchange is in flight;
  - rejoin and unpack.
- **Verified:** 2 ranks match the serial solver to 2×10⁻¹⁵, energy 2×10⁻¹⁵, ∇·B 4×10⁻¹⁴, shared faces identical
  (`--test bridge`).
- **Build:** no CUDA toolkit or MPI headers; both are loaded at run time (the CUDA driver API, and the MPICH ABI for MPI).
  With no system compiler, `pip install pybind11 ziglang` is enough.
- **Limits:**
  - `OverlapStepper` (the stream-overlapped, MPI-exchanging one) stays ideal-gas ideal MHD with CT, 2D Cartesian,
    periodic y and periodic or MPI-cut x; the 3D and non-ideal steps run through `NativeStepper` on one GPU only;
  - dt is fixed during a call, so the caller checks the CFL limit between batches;
  - host-staged MPI only. GPU-direct exchange (NCCL, or CUDA-aware MPI on device pointers) is **not implemented**:
    neither exists on this Windows machine with one GPU (NCCL is Linux-only, and Intel MPI on Windows does not accept
    device buffers), so it could not be run or tested, and untested exchange code is not shipped. Ranks have only shared
    one GPU, so **overlap and multi-node scaling are not measured**;
  - within a batch, conduction or viscosity may stiffen past the planned margin; that is not checked mid-batch;
  - graph replay was already little Python overhead, so the gain so far is freedom from the GIL, not raw speed.

## Multi-GPU domain decomposition

`aegis.parallel.distributed(MHDSolver3D, cfg)` (or `MHDSolver`) run under `mpiexec` splits the grid into x
slabs, one per rank, each keeping the global dx to the last bit. Ghost layers of the cells, the CT face fields
and the liner stress are swapped with the neighbours, the edge EMFs on a shared x-face are taken from the left
rank on both sides (so both update the shared face identically and ∇·B stays at round-off), and dt is the
global minimum. Halos go device to device through NCCL where CuPy has it (Linux), otherwise through MPI staged
in host memory. `scripts/mpi_check.py` compares 2 and 3 ranks with the single-domain solver: 2D Orszag-Tang
with resistivity, aluminium with strength and spall, and a 3D field box agree to 10⁻¹⁵ to 2×10⁻¹⁴ with identical
total energy. Not decomposed yet: r-z geometry, conduction, viscosity and FLD (they raise). Only the MPI path has
been run here (one GPU, Windows, Intel MPI from `pip install impi-rt`); the NCCL path is written but untested,
and the 512³ scale is a memory estimate (about 1 GB per field copy), not a measured run.

## Performance

The hot paths are fused CUDA kernels (conversions, MUSCL, the CT corner EMF; HLLD reads any axis without
transposing), the right-hand side has no host synchronisation, and in 2D with CT each SSP-RK3 step is captured
once as a CUDA graph and replayed (`use_cuda_graphs`), bit-identical to the uncaptured step. On a Quadro P1000
under Windows a 128 x 128 ideal MHD step went from about 140 ms to 22 ms, a 16 x 4 step from 140 ms to 9 ms.
