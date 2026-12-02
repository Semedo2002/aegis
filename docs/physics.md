# Physics modules

Every module below is off unless its config key is set. Each one has a verification test in
`python main.py --test all` (see [verification.md](verification.md)).

- [Equation of state](#equation-of-state)
- [Constrained transport and geometry](#constrained-transport-and-geometry)
- [Resistivity](#resistivity)
- [Thermal conduction](#thermal-conduction)
- [Nernst and Ettingshausen effects](#nernst-and-ettingshausen-effects)
- [Hall term and anisotropic resistivity](#hall-term-and-anisotropic-resistivity)
- [Two-temperature plasma](#two-temperature-plasma)
- [Viscosity](#viscosity)
- [Ion conduction and gyroviscosity](#ion-conduction-and-gyroviscosity)
- [Liner strength and spall](#liner-strength-and-spall)
- [Optically thin radiation](#optically-thin-radiation)
- [RLC drive circuit](#rlc-drive-circuit)

## Equation of state

Two materials, selected by the tracer:

| tracer | key | laws |
|---|---|---|
| 0 (fuel) | `eos_fuel` | `ideal` (`gamma`), `stiffened` (`p_inf`) |
| 1 (liner) | `eos_liner` | `ideal`, `stiffened` (`gamma_liner`, `p_inf_liner`), `mie_gruneisen` (`mg_rho0`, `mg_c0`, `mg_s`, `mg_gamma0`) |

Each law is written as

```math
\varepsilon = \phi_1(\rho)\,p + \phi_2(\rho).
```

Mixed cells blend $\phi_1$ and $\phi_2$ linearly in the tracer, which is then a volume fraction advected
non-conservatively with the face values the energy flux uses (Shyue 1998). A material interface at uniform
$p$ and $u$ therefore stays in equilibrium. The HLLD kernel takes each face state's internal energy and sound
speed from the EOS; with one ideal gas the solver runs the original code path. Both the 2D and 3D solvers
support it. The examples take an aluminium liner in SI:

```
python examples/nearstar_mtif3_validation.py --eos-liner stiffened       # Al, gamma/p_inf fitted to its Hugoniot
python examples/nearstar_mtif3_validation.py --eos-liner mie_gruneisen   # Al: rho0 2700, c0 5328, s 1.338, Gamma0 2
python examples/mtif_flux_compression.py --eos-liner stiffened --p-inf-gpa 20 --gamma-liner 3.8
```

## Constrained transport and geometry

The magnetic field is face centred and evolved by constrained transport (Gardiner & Stone 2005): edge EMFs
come from the HLLD fluxes with upwinded corrections, so the face divergence stays at round-off (about
$10^{-15}$) in 2D and 3D. `set_vector_potential` initialises any field divergence-free; otherwise the faces
are built from the cell values. `div_b="glm"` keeps the cell-centred GLM/Powell scheme the published sieve
study used (the experiment scripts and the RMI benchmark pin it, so their results reproduce).

### Axisymmetric (r, z)

`geometry="cylindrical"` runs the 2D solver in $(r, z)$: $x$ is the radius with a reflecting axis at $x = 0$,
$y$ is the axial coordinate, and the out-of-plane components are $-v_\phi$ and $-B_\phi$.

- Fluxes are area weighted, and the geometric sources

  ```math
  \frac{\rho v_\phi^2 - B_\phi^2 + p_T}{r}, \qquad -\frac{\rho v_r v_\phi - B_r B_\phi}{r}
  ```

  are added.
- $B_\phi$ follows $(\nabla\times E)_\phi = \partial_z E_r - \partial_r E_z$ with plain flux differences (no
  metric factor; the toroidal flux is conserved).
- CT updates $B_z$ with $r$-weighted edge EMFs ($E_\phi = 0$ on the axis).

### 3D cylindrical (r, θ, z)

The 3D solver runs `geometry="cylindrical"` with scale factors $(1, r, 1)$:

- Cells are $r\,dr\,d\theta\,dz$. The radial flux divergence is $\frac{1}{r}\partial_r(rF)$ and the azimuthal
  one $\frac{1}{r}\partial_\theta F$, with the same momentum sources as 2D.
- The CT faces $(B_r, B_\theta, B_z)$ follow Stokes' theorem on the curved faces, so the cylindrical divergence
  stays at round-off:

  ```math
  \partial_t B_r = -\frac{1}{r}\partial_\theta E_z + \partial_z E_\theta, \qquad
  \partial_t B_\theta = -\partial_z E_r + \partial_r E_z, \qquad
  \partial_t B_z = -\frac{1}{r}\partial_r (r E_\theta) + \frac{1}{r}\partial_\theta E_r .
  ```

- With `x_min = 0` the domain contains the axis ($\theta$ over $2\pi$, even cell count). Ghost cells behind the
  axis are the cells at $\theta + \pi$ with the $r$ and $\theta$ components reversed. $E_z$ on the axis takes its
  $\theta$ average ($E_z$ is single-valued there), and the axis cell's cell-centred $B_r$ keeps all the
  $m \ge 1$ part of the outer face value.
- Without $\theta$ variation it reproduces the 2D r-z solver to $1.6\times10^{-14}$, and an $m = 1$ blob carried
  onto the axis along a uniform field converges with resolution (`--test cylindrical3d`).
- It covers ideal MHD with the EOS options and the tracer; the other 3D physics modules are Cartesian.

**Azimuthal filter.** The azimuthal spacing $r\,d\theta$ shrinks toward the axis and would set the time step.
`cyl_filter=True` filters the rings with $r\,d\theta <$ `cyl_filter_frac` $\cdot\,dr$:

- Their tendencies (RK rates of the cell variables and the edge EMFs) keep only the azimuthal Fourier modes

  ```math
  m \le m_\text{crit}(r) = \max\left(m_\text{keep},\ \lfloor \pi r / dr \rfloor\right),
  ```

  with $m_\text{keep}$ = `cyl_filter_mkeep` = 2 by default, so $m = 0, 1, 2$ are never touched.
- The time step then uses the resolved spacing $\pi r / m_\text{crit}$, about $dr$ as in r-z.
- $m = 0$ is untouched, so ring sums (mass, energy) are unchanged, and $B$ still follows from $-\nabla\times E$,
  so $\nabla\cdot B$ stays at round-off.
- The blob of `--test cylindrical3d` crosses the axis in 16x fewer steps with the same centroid and field error
  (`--test cyl_filter`).
- Strong shocks through the axis (`--test noh_cyl3d`): the cylindrical Noh implosion of a cold gas at Mach 775
  stays finite and its shock radius converges to the exact $r = t/3$ (14%, 1.9%, 1.3% off at 32, 64, 128 radial
  cells; post-shock density 19.9, 13.9, 15.6 against 16, with the usual wall-heating error near the axis). With
  $m = 1$ and $m = 3$ density perturbations the filter takes 4.5x (32 x 48) to 12x (64 x 96) fewer steps;
  $m = 0$ and $m = 1$ agree with the unfiltered run to 0.3% and 3% everywhere, every mode agrees to
  $5\times10^{-6}$ outside the filtered rings, and inside them $m = 3$ is removed by design.
- The cost is that structure finer than $m_\text{crit}$ is removed near the axis. It uses CuPy's FFT (cuFFT;
  with the pip CUDA wheels, `pip install aegis-mhd[fft]`).

## Resistivity

`eta_model` selects one of:

| model | resistivity |
|---|---|
| `constant` (default) | `eta_resistivity` everywhere |
| `material` | `eta_fuel` where the tracer is 0, `eta_liner` where it is 1, log blend between |
| `spitzer` | $\eta = \eta_S\,T^{-3/2}$ with $\eta_S$ = `eta_spitzer`, $T = p/\rho$ floored at `eta_T_min`, capped at `eta_max` |

Face values use the harmonic mean, so a conductivity jump carries the series resistance of the two cells. The
resistive terms stay in face-flux form and conserve energy exactly, and `cumulative_ohmic_heating` integrates
$\eta J^2$. The explicit time step uses the largest $\eta$ on the grid. The examples take SI conductivities:

```
python examples/mtif_flux_compression.py --sigma-liner 3.5e7          # aluminium liner, S/m
python examples/nearstar_mtif3_validation.py --eta-model spitzer --sigma-liner 3.5e7
```

## Thermal conduction

Magnetized electron conduction in the fuel (liner fraction below `cond_tracer_max`):

```math
\mathbf{q} = -\left[\kappa_\perp \mathbf{I} + (\kappa_\parallel - \kappa_\perp)\,\mathbf{b}\mathbf{b}\right]\cdot\nabla T,
\qquad \kappa_\parallel = \kappa_0\,T^{5/2},
```

with $\kappa_0$ = `cond_kappa0`, $T = p/\rho$, and $\kappa_\perp$ from Braginskii's $Z = 1$ fit

```math
\frac{\kappa_\perp}{\kappa_\parallel} = \frac{4.664\,x^2 + 11.92}{3.1616\,(x^4 + 14.79\,x^2 + 3.7703)},
\qquad x = \omega_{ce}\tau_e = x_0\,\frac{|B|\,T^{3/2}}{\rho},
```

$x_0$ = `cond_x0`.

- **Wall:** at a fuel-liner face the fuel conducts to the liner as an isothermal wall at `cond_wall_T` (a
  Dirichlet condition half a cell away, with the fuel's anisotropic $\kappa$, so a field parallel to the wall
  insulates it). The heat goes into the liner cell, so total energy is conserved exactly.
  `cond_wall="insulating"` and `cond_perp="simple"` ($1/(1 + x^2)$) restore the earlier choices.
  Non-periodic domain faces are insulating.
- **Discretisation:** fluxes live on cell faces. The gradient normal to a face is a two-point difference, and the
  transverse gradients are van Leer limited (Sharma & Hammett 2007), which keeps strongly anisotropic
  conduction from creating new temperature extrema.
- **Time stepping:** a split step integrated with RKL2 super-time-stepping (Meyer, Balsara & Aslam 2014), about
  $\sqrt{\Delta t / \Delta t_\text{explicit}}$ stages, so it never limits the hydrodynamic time step.
- `units.braginskii_kwargs` gives the Spitzer-Braginskii coefficients in code units ($\kappa_\parallel$ at 1 keV
  within 1.1% of the Spitzer value).

Ion conduction is a separate term (two-temperature mode, [below](#ion-conduction-and-gyroviscosity)).

## Nernst and Ettingshausen effects

`nernst_coeff` (from `units.braginskii_kwargs(..., nernst=True)`, or `--nernst` in the examples) adds the
Nernst term to Ohm's law,

```math
\mathbf{E}_N = -\mathbf{v}_N \times \mathbf{B}, \qquad
\mathbf{v}_N = -\frac{\beta_\wedge}{e|B|}\,\nabla_\perp (k T_e),
```

with Braginskii's $Z = 1$ coefficient $\beta_\wedge$. The field is carried down the temperature gradient,
toward cold walls.

- It enters CT as an upwinded edge EMF, so $\nabla\cdot B$ stays at round-off, and the time step respects
  $|v_N|$.
- Its Onsager partner, the Ettingshausen heat flux $(\beta_\wedge k T_e / e)\,\mathbf{b}\times\mathbf{J}$, and the
  Poynting flux of $\mathbf{E}_N$ enter the energy equation as face fluxes, so total energy is conserved exactly.
- 2D solver (Cartesian and r-z) and 3D. In 3D the Nernst EMF sits on all three edge orientations with the same
  upwinding, and a z-invariant 3D run reduces to the 2D scheme (to $7\times10^{-12}$ over 1240 steps, the two forms
  summing in a different order).

## Hall term and anisotropic resistivity

`aegis/hall.py` adds to the induction and energy equations the part of the generalized Ohm's law beyond
$\eta\mathbf{J}$:

```math
\mathbf{E}' = d_i\,\frac{\mathbf{J}\times\mathbf{B}}{\rho} + (\eta_\perp - \eta_\parallel)\,\mathbf{J}_\perp,
\qquad \mathbf{J}_\perp = \mathbf{J} - (\mathbf{b}\cdot\mathbf{J})\,\mathbf{b}.
```

- $d_i$ = `hall_di` is the ion inertial length at unit density in code units (the Hall term
  $\mathbf{J}\times\mathbf{B}/(e n_e)$ for $Z = 1$).
- `eta_perp_ratio` $= \eta_\perp/\eta_\parallel$ (1.96 for a magnetized $Z = 1$ Spitzer plasma). The configured
  resistivity, any `eta_model`, is the parallel value.
- $\mathbf{J}$ and $\mathbf{B}$ are formed on the cell corners for $E'_z$, which joins the CT corner EMF, and on
  the faces for $E'_x, E'_y$, which move $B_z$ in flux form. The energy equation gets the Poynting flux
  $\mathbf{E}'\times\mathbf{B}$, so total energy and $\nabla\cdot B$ stay at round-off.
- Whistlers set an explicit time step, $\omega = d_i |B| k^2/\rho$ at the grid scale (kept at 0.75 of the
  SSP-RK3 imaginary-axis bound at cfl 0.3).
- 2D Cartesian with CT. The electron pressure gradient term is not included.

## Two-temperature plasma

`two_temp=True` carries the electron entropy $s_e = p_e/\rho^\gamma$ as an advected scalar (electrons are
compressed adiabatically; shock heating goes to the ions), with

```math
\theta_e = \frac{1+Z}{Z}\,\frac{p_e}{\rho}, \qquad \theta_i = (1+Z)\,\frac{p_i}{\rho}
```

($Z$ = `z_ion`). Electron-ion equilibration relaxes $\theta_e - \theta_i$ exactly at rate $(1+Z)\nu$, with
$\nu$ = `te_eq_coeff` $\cdot\,\rho/\theta_e^{3/2}$, at fixed total energy. Conduction, bremsstrahlung, Ohmic and
Ettingshausen heating act on the electrons. `units.twotemp_kwargs` gives the Spitzer equilibration coefficient
in code units.

## Viscosity

`visc_coeff` adds Braginskii parallel viscosity,

```math
\Pi = -3\eta_0\left(\mathbf{b}\mathbf{b} - \tfrac{1}{3}\mathbf{I}\right)\left(\mathbf{b}\mathbf{b} : \nabla\mathbf{v} - \tfrac{1}{3}\nabla\cdot\mathbf{v}\right),
```

which reduces to isotropic Navier-Stokes where $B = 0$. Stresses are face fluxes of momentum and energy (energy
conserved exactly), integrated as an RKL2 split step like conduction (`units.viscosity_kwargs`).

## Ion conduction and gyroviscosity

**Ion conduction.** In two-temperature mode `cond_kappa_i0` adds ion heat conduction on
$\theta_i = (1+Z)p_i/\rho$:

```math
\kappa_{i,\parallel} = \kappa_{i0}\,\theta_i^{5/2}, \qquad
\kappa_{i,\perp} = \frac{\kappa_{i,\parallel}}{1 + x_i^2}, \qquad
x_i = x_{0,i}\,\frac{|B|\,\theta_i^{3/2}}{\rho},
```

with $\kappa_{i0}$ = `cond_kappa_i0` and $x_{0,i}$ = `cond_x0_i`. It is the same RKL2 split step as the
electrons, with the electron pressure held (the electron entropy is untouched) and the energy conserved.

**Gyroviscosity.** `gyro_di` adds the ion gyroviscous stress (Braginskii $\eta_3/\eta_4$, the non-dissipative
finite-Larmor-radius part) in its compact form

```math
\Pi = \frac{p_i}{4\Omega_i}\left[(\mathbf{b}\times W)\cdot(\mathbf{I} + 3\mathbf{b}\mathbf{b}) + \text{transpose}\right],
\qquad \Omega_i = \frac{|B|}{d_i},
```

where $d_i$ = `gyro_di`. For $\mathbf{b} = \hat z$ this is $\Pi_{xx} = -\Pi_{yy} = -\eta_3 W_{xy}$,
$\Pi_{xy} = \eta_3 (W_{xx} - W_{yy})/2$, with $\eta_3 = p_i/(2\Omega_i)$.

- It enters as face fluxes of momentum and energy, so both are conserved, and it does no work ($\Pi : W = 0$).
- A fast wave across $B$ then has the FLR dispersion $\omega^2 = k^2 c_f^2 + (\eta_3 k^2/\rho)^2$.
- The dispersive waves set an explicit step like the Hall term.
- $p_i$ is $p - p_e$ in two-temperature mode and $p/(1+Z)$ otherwise. 2D Cartesian.

## Liner strength and spall

`strength=True` gives the liner (volume fraction above 0.5) a deviatoric stress $(S_{xx}, S_{yy}, S_{xy})$
evolved by a hypoelastic Jaumann rate with shear modulus $G$ = `shear_modulus`, and returned radially to the
von Mises surface $\sqrt{3J_2} = Y$ (`yield_strength`) after each step.

- The stress enters the momentum and energy fluxes (and the hoop term in r-z).
- The time step uses the longitudinal speed $c_L = \sqrt{c^2 + 4G/(3\rho)}$.
- Where the tension exceeds `spall_strength` the cell is marked damaged: no tension ($p \ge 0$) and no strength
  from then on.
- `units.strength_kwargs` converts SI moduli.
- In 3D the stress gains $S_{xz}$ and $S_{yz}$, and the Jaumann rotation the full spin tensor. A z-invariant 3D
  run matches the 2D solver to $10^{-13}$, and a shear wave along z oscillates at $k\sqrt{G/\rho}$ to 0.3%.

## Optically thin radiation

Optically thin bremsstrahlung (NRL formulary, $n$ in m⁻³),

```math
P = 1.69\times10^{-38}\,Z\,n_e^2\,\sqrt{T_\text{eV}}\ \ \text{W/m}^3,
```

acts on the fuel only: where the liner fraction is below `rad_tracer_max` (0.1) and $T$ is above `rad_T_min`.

- It is a split step after each time step, using the exact solution at fixed density ($\sqrt{T}$ falling
  linearly in time), so it is stable for any time step.
- The energy removed accumulates in `cumulative_radiated_energy` and enters the energy budget.
- `units.bremsstrahlung_kwargs` converts to code units; the examples take `--enable-rad`, `--z-eff`,
  `--t-rad-min-ev`.

At the examples' default parameters the fuel stays below 1 eV and nothing radiates; a hot dense core does:

```
python examples/mtif_flux_compression.py --enable-rad --v-ref-kms 100 --rho-ref 100
```

For diffusion radiation (grey and multigroup FLD) see [radiation.md](radiation.md).

## RLC drive circuit

`aegis/circuit.py` replaces a prescribed liner velocity with a capacitor bank ($C$, $V_0$, series $L_0$ and
$R$) whose current runs up an r-z liner and back through a return can at $r_\text{return}$. The circuit is

```math
\frac{d(LI)}{dt} = V - RI, \qquad
L = L_0 + \frac{\mu_0 \ell}{2\pi}\left\langle \ln\frac{r_\text{return}}{r_\text{out}} \right\rangle,
\qquad\text{i.e.}\qquad
\frac{dI}{dt} = \frac{V - RI - I\,\dot L}{L},
```

integrated by the trapezoid rule in flux form (an exact energy identity for a fixed load).

- The liner feels the $\mathbf{J}\times\mathbf{B}$ force of its surface current, $f = P_B(r)\,\partial_r C$ on its
  outer side with $P_B = \mu_0 I^2/(8\pi^2 r^2)$, applied as an exact kinetic-energy kick each step.
- The inductance increment of each step is the one whose mechanical work, $(L_1 - L_0) I_0 I_1/2$ for this
  scheme, equals the work the grid received, so bank + liner conserve energy to round-off. The geometric
  inductance of the liner's actual outer radius is reported alongside (they agree to 1% at 64-96 cells across
  the liner region).
- The FCG and MagLIF examples take `--capacitance-uf`, `--voltage-kv`, `--inductance-nh`, `--resistance-mohm`
  and `--r-return-mm`; the liner then starts at rest.
- Verified against the analytic RLC discharge ($3\times10^{-7}$) and an incompressible thick-shell liner on the
  same circuit (outer radius to 1.3% of the distance moved, current to 0.1%).
