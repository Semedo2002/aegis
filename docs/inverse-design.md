# Differentiable solver and inverse design

`aegis/autodiff.py` computes exact gradients of objectives of a simulation with respect to its inputs by a
discrete adjoint (reverse mode):
- **Tape:** a small reverse-mode tape for NumPy / CuPy arrays (`Tensor`, `record()`, `backward()`): each operation
  stores its vector-Jacobian product.
- **Twin:** `DiffMHD`, a twin of `MHDSolver`'s ideal-MHD step written with those operations, following
  `hlld_kernel.cu` and the fused MUSCL / CT-EMF kernels line by line: van Leer MUSCL, HLLD, Gardiner-Stone
  corner EMF, SSP-RK3, the same boundary conditions, Cartesian or r-z. A forward run reproduces the CUDA solver
  to round-off.
- **Adjoint:** checkpointed. The forward pass stores the state after every step; the backward pass re-runs one
  step at a time under the tape and carries the adjoint state back. One backward pass gives $dJ/dp$ for every
  parameter at about 3-4x the forward cost.
- **What can depend on parameters:**
  - the initial state, built from Tensor operations (`cells_to_state`);
  - a boundary drive ($B_\phi$ on the outer radial boundary, a magnetic piston for a current $I(t)$);
  - a running objective (summed over steps with weight dt) and a final objective.
  Time steps come from the forward run's CFL condition and are held fixed.
- **Differentiability:** the scheme is piecewise smooth (limiter, HLLD branches, floors); the gradient is that of
  the branch taken. Exactly symmetric states sit on a kink. With z-uniform data the van Leer limiter sees zero
  slopes, so the one-sided derivatives differ there; start designs slightly off symmetry. Finite differences
  agree with the adjoint only where their step stays inside one smooth piece.
- **RLC drive:** `DiffMHD(..., circuit=lambda p: (V0, C, L, R))` couples a capacitor bank to the magnetic piston
  ($B_\phi(r_\text{max}) = I/(2\pi r_\text{max})$), and the circuit is part of the differentiable state ($I$, $V_C$, resistor
  energy):
  - the load takes exactly the RK-weighted power that enters the grid through r_max, with an implicit-midpoint
    step solved as one scalar quadratic, so bank + resistor + grid energy is conserved to round-off;
  - adjoint derivatives with respect to V0, C, L and R match central differences to 10⁻⁹
    (`--test rlc_adjoint`);
  - `yield_proxy` is a smooth fusion-yield stand-in ($\sum \rho^2\theta^4$ over the fuel), kept so earlier results
    reproduce; `fusion_rate` (below) is the calibrated yield;
  - `examples/optimize_liner_shape.py --circuit` optimises the liner shape and the bank capacitance (pulse
    timing, at fixed stored energy) together. Default run (56 x 32, 12 iterations, ~40 min on one CPU core):
    - the peak window field goes from 17.3 B0 to 24.2 B0 (smooth time maximum; instantaneous 25 → 33 B0);
    - C goes from 0.60 to 0.515 together with an axial reshaping of the liner;
    - adjoint vs central difference: 10⁻⁷ (`results/liner_optimization/`).
- **Calibrated yield (`fusion_rate`):** thermonuclear reactions per unit time over the fuel from the Bosch-Hale (1992)
  reactivities (`physics.bosch_hale`: DT, D-3He and both DD branches, within 0.04% of their tabulated values), with
  SI units given by L0, v0, rho0, as a step objective. It is the yield of the hydrodynamic history: no burn depletion,
  alpha heating or radiation.
- **Drive waveform (`spline_current_drive`):** I(t) as a natural cubic spline through knot values, exactly linear in
  them, so one adjoint pass gives the gradient with respect to every knot. Adjoint vs central differences for 5 knots
  and a shape mode: 3×10⁻⁷ or better (`--test fusion`). `examples/optimize_drive_waveform.py` optimises 6 knots and 2 shape
  modes together at a fixed drive budget ($\int I^2\,dt$): the DT yield of that r-z liner (32 x 16) goes from 8.5×10¹⁰
  (linear ramp) and 6.4×10¹¹ (constant current) to 4.0×10¹² reactions, with an early strong pulse; the shape modes stay at
  zero (`results/drive_waveform/`). One configuration, no burn physics: a demonstration, not a design.
- **Scope:** ideal gas, ideal MHD with `div_b='ct'`, 2D (Cartesian or r-z). It refuses resistivity, EOS tables,
  transport, radiation, strength and 3D. There is no 3D adjoint: non-axisymmetric target shapes cannot be optimised
  with it.
- **Inverse design:** `examples/optimize_liner_shape.py` optimises the axial shape $R(z) = R_0 + \sum_k a_k \cos(2\pi k z/L)$
  of an imploding liner (fixed mass and kinetic energy) to maximise the peak axial field on the axis at the
  mid-plane, by projected Adam on adjoint gradients; `--drive` adds a magnetic piston and reports dB_peak/dI.
  The design is axisymmetric (a fully 3D liner is outside the 2D twin).
  Default run (56 x 32, 3 modes, 12 iterations, ~30 min on one CPU core): the peak window field rises
  steadily from 7.4 B0 to 11.7 B0 (smooth time maximum; the instantaneous peak goes from 9.3 to 14.8 B0). The
  optimiser pulls the liner inward at the mid-plane, with the first mode at its bound |a_1| = 0.15. The adjoint
  dB_peak/da_1 agrees with a central difference (h = 10⁻⁸) to 4×10⁻⁹
  (`results/liner_optimization/`).
