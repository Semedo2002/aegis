# Model and numerical limitations

What the code does not do, gathered in one place. Each topic page also lists the limits of its own module.
Limits of the magnetic sieve study itself are in [sieve-study.md](sieve-study.md#limits-of-the-study).

## Materials

- Ideal gas ($\gamma = 5/3$) by default; there is no phase change.
- Liner strength is elastic-perfectly plastic (constant $G$ and $Y$, no work or rate hardening, no thermal
  softening) with a threshold spall model.
- The stiffened-gas fit to a Hugoniot is exact at one particle velocity only.
- Mixed cells use the isobaric mixture rule, which is exact for stiffened gases and approximate for
  Mie-Gruneisen. In mixed cells the temperature is taken from the mixture pressure and density.
- Opacities are within 2% of TOPS only at TOPS's own temperatures, for Z ≤ 30. Between them, and for Au and Pb,
  the error is not known (see [materials.md](materials.md#tops-opacity-tables-z--30)).

## Transport

- Viscosity is the Braginskii parallel part plus the gyroviscous (FLR) stress, without the dissipative
  perpendicular terms ($\eta_1$, $\eta_2$). Gyroviscosity is 2D Cartesian only.
- Thermal conduction is electron (Braginskii $\kappa_\perp$ fit, no Righi-Leduc term) and, in two-temperature
  mode, ion ($1/(1 + x_i^2)$ cross-field form). The liner is treated as an isothermal heat sink.
- At grid-oblique field angles the limited conduction scheme adds numerical cross-field diffusion that falls at
  second order with resolution.

## Electromagnetics

- The Hall term and anisotropic resistivity are 2D Cartesian only (not r-z or 3D), without the electron pressure
  gradient term of Ohm's law. The cross-field resistivity uses the strongly magnetized ratio wherever $B$ is
  nonzero.
- The `material` resistivity model takes $\eta$ from the passive tracer, so it is only as sharp as the
  numerically smeared liner/fuel interface. The `spitzer` model needs its temperature floor and cap, and in the
  cold, dense default of the examples it sits at the cap.

## Radiation

- Optically thin bremsstrahlung, or grey / multigroup flux-limited diffusion with no radiation pressure and a
  single gas temperature, coupled by first-order operator splitting. Power-law opacities unless a table is
  supplied.

## Geometry and numerics

- 3D cylindrical (r, θ, z) covers ideal MHD only; resistive, transport, strength and radiation modules are
  Cartesian in 3D.
- The near-axis time step in 3D cylindrical needs the azimuthal filter (`cyl_filter`), which removes azimuthal
  structure finer than about $dr$ on the inner rings.
- The Cartesian 2D MTIF examples are cross-sections with a four-fold grid imprint; use `examples/maglif_rz.py`
  for an axisymmetric implosion.
- The differentiable solver is 2D ideal MHD only (no 3D adjoint).
- AMR is 2D Cartesian, two levels.
- Multi-GPU scaling has not been measured: all runs here shared one GPU.
