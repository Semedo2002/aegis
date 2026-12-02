# Applications: MTIF, flux compression and the RMI benchmark

Worked applications of the solver to magnetized target inertial fusion (MTIF), magnetically driven flux
compression, and a high-Mach MHD Richtmyer-Meshkov benchmark. The physics modules they use are described in
[physics.md](physics.md). The example parameters are illustrative, not taken from any experiment.

- [MTIF liner implosions](#mtif-liner-implosions)
- [3D target asymmetries](#3d-target-asymmetries)
- [Flux compression generator (FCG)](#flux-compression-generator-fcg)
- [Benchmark: high-Mach MHD Richtmyer-Meshkov instability](#benchmark-high-mach-mhd-richtmyer-meshkov-instability)

## MTIF liner implosions

Resistivity, EOS, radiation, conduction, two-temperature physics and viscosity run in 2D and 3D, and z-invariant
3D slabs reproduce the 2D solver to round-off. Nernst and strength also run in 3D; r-z geometry is 2D.

### Commands

```bash
# liner-driven flux compression: stiffened-gas aluminium liner with finite conductivity
python examples/mtif_flux_compression.py --eos-liner stiffened --sigma-liner 3.5e7

# the same at hot, dense core scales (~100 eV), where bremsstrahlung matters
python examples/mtif_flux_compression.py --enable-rad --v-ref-kms 100 --rho-ref 100

# synthetic b-dot probe signals for an MTIF-3-style implosion, Mie-Gruneisen aluminium liner
python examples/nearstar_mtif3_validation.py --eos-liner mie_gruneisen --sigma-liner 3.5e7

# magnetized conduction on a 0.5 mm target at ~100 eV (--braginskii: physical omega_ce tau_e, the
# default; --kappa-ratio R: fix k_par/k_perp = R in the initial fuel instead; --kappa-ratio 1: unmagnetized)
python examples/mtif_flux_compression.py --enable-conduction --v-ref-kms 100 --r-ref-mm 0.5

# 3D target asymmetries: axis tilt and azimuthal liner modes against 2D and 3D references
python examples/mtif_3d_asymmetry.py --tilts 0.5 1 2 --modes 2 4

# MagLIF-style implosion in axisymmetric (r, z) with an axial liner ripple (magneto-Rayleigh-Taylor seed);
# --enable-conduction --nernst --v-ref-kms 100 --r-ref-mm 0.5 adds magnetized transport on a hot small target
python examples/maglif_rz.py

# flux compression generator: a metal liner coasting at v0 squeezes a seed field in r-z (see below)
python examples/fcg_flux_compression.py --liner-material al --b0-tesla 5 --v0-kms 3 --enable-strength
python examples/fcg_flux_compression.py --liner-material cu --enable-strength --out results/fcg_compression_cu
```

With conduction on, the summaries report the heat conducted out of the hot spot (core gas above half the
peak core temperature) as a percentage of its peak thermal energy, and the field's suppression of conduction
there: the sum of grad T . K . grad T over the hot spot with the field off divided by the sum with it on, for
the state at turnaround. In 2D the field is axial, so all in-plane conduction is across B; the fuel conducts
into the liner as an isothermal wall. On the 0.5 mm, 100 km/s target (512²) the hot spot loses 7.9% of its
peak thermal energy with Braginskii magnetization, and at turnaround the core holds 39.8 units of thermal
energy against 21.9 unmagnetized (`--kappa-ratio 1`): the field keeps 1.8x more heat in the fuel. Without a
field the hot-spot loss is not a useful number: the core is nearly isothermal, so heat crosses the moving
half-maximum surface back and forth and the integral (130x the hot spot's peak energy, more than the whole
system's thermal energy) counts that gross flow, not a net loss; compare core thermal energies instead. At
the examples' default scales (fuel near 0.01 eV) conduction is negligible.

### 3D multi-physics parity and magnetized conduction

The two-material EOS with volume-fraction interfaces, bremsstrahlung and anisotropic conduction all run in
the 3D solver, sharing their kernels with 2D; a z-invariant 3D slab reproduces the 2D solver to round-off
(`--test parity3d`). Conduction follows $\kappa_\parallel \propto T^{5/2}$ along B and $\kappa_\perp = \kappa_\parallel/(1 + (\omega_{ce}\tau_e)^2)$
across it, with Sharma & Hammett (2007) limited transverse gradients so that strongly anisotropic heat flow
creates no new temperature extrema, and RKL2 super-time-stepping so that it never limits the hydrodynamic time step.

## 3D target asymmetries

`examples/mtif_3d_asymmetry.py` implodes the liner in 3D (64² x 32, z periodic) with a uniform axial seed
field, so ∇·B = 0 for any target shape. A tilt is an axis displacement $\delta x(z) = A\sin(2\pi z/L_z)$ whose
largest slope equals the tilt angle (a uniform tilt cannot be periodic); the modes are liner radii
$R\,(1 + 0.02\cos m\phi)$. Conduction on, Braginskii magnetization, 0.5 mm / 100 km/s scales:

| case | convergence ratio | peak mean core B / B₀ | peak-B spread in z | field tilt (rms B⊥/B_z) | hot-spot conduction loss | field suppression at turnaround |
|---|---|---|---|---|---|---|
| 2D baseline | 5.01 | 21.52 | - | - | 3.64% | 5.2×10⁴ |
| 3D reference | 5.01 | 21.52 | 0 | 0 | 3.64% | 5.2×10⁴ |
| tilt 0.5 deg | 5.01 | 21.51 | 5.5×10⁻⁴ | 4.3×10⁻³ | 3.91% | 4.2×10⁴ |
| tilt 1 deg | 5.01 | 21.51 | 8.9×10⁻⁴ | 8.0×10⁻³ | 4.12% | 2.9×10⁴ |
| tilt 2 deg | 5.01 | 21.50 | 1.0×10⁻³ | 1.6×10⁻² | 4.86% | 1.4×10⁴ |
| m = 2 | 4.73 | 20.96 | 0 | 0 | 4.64% | 1.1×10⁵ |
| m = 4 | 4.48 | 20.39 | 0 | 0 | 4.70% | 5.5×10⁴ |

The unperturbed 3D run matches the 2D baseline exactly. Up to 2 deg, tilt barely changes the compression
(peak field -0.1% at 2 deg) but bends the core field lines in proportion to the tilt, which opens a parallel
conduction path: the field's suppression of conduction in the hot spot falls 3.8x between 0 and 2 deg and the
hot spot's conductive loss rises from 3.6% to 4.9% of its peak thermal energy. The 2% azimuthal modes cost
more peak field (-2.6% for m = 2, -5.3% for m = 4) and raise the loss to 4.6-4.7% through the larger hot-spot
surface, while the field lines stay axial. The axis displacement is at most 0.18 cells at this resolution, so
it is invisible in density slices and shows only in these integrated metrics; energy closes to 3×10⁻¹⁴ or
better in every run. The loss counts only cells the scheme conducts as fuel (liner fraction below
`cond_tracer_max`); cells above it are the isothermal wall's heat sink.

## Flux compression generator (FCG)

`examples/fcg_flux_compression.py` models a cylindrical magnetic flux compression generator in axisymmetric
(r, z): a solid aluminium or copper liner, already launched inward at v0 by an explosive or pulsed-power
drive, crushes an axial seed field B0 trapped in its cavity. Constrained transport keeps ∇·B at round-off;
the liner has a Mie-Gruneisen EOS (linear Us-Up Hugoniot), optional von Mises strength and spall
(`--enable-strength`), and its cold metal conductivity (Al 3.5×10⁷, Cu 5.8×10⁷ S/m), with Spitzer resistivity
(capped at `--sigma-min`) in the cavity gas and Ohmic heating everywhere. Each run writes `diagnostics.csv`
(time, on-axis and peak B, the b-dot voltage of a 1 mm² loop, flux in the cavity, magnetic pressure over
yield P_B/Y, von Mises stress, spall), `summary.json`, `fcg_signals.png` and `fcg_implosion.gif` (density and
von Mises stress with field lines).

```
python examples/fcg_flux_compression.py --liner-material al --b0-tesla 5 --v0-kms 3 --enable-strength
python examples/fcg_flux_compression.py --liner-material cu --enable-strength --out results/fcg_compression_cu
python examples/fcg_flux_compression.py --quick --check      # 128 x 16 smoke run
```

Liner R0 = 30 mm, 3 mm thick, 20 mm axial period with a 0.5% mode-2 ripple, v0 = 3 km/s at mid-wall, B0 = 5 T,
256 x 128 cells (0.16 mm):

| | Al (6061) | Cu (OFHC) |
|---|---|---|
| turnaround | 8.42 us | 8.46 us |
| peak on-axis field | 506 T (101 B0) | 1079 T (216 B0) |
| field-radius convergence | 10.1 | 14.6 |
| flux left in the cavity at turnaround | 93.6% (ideal MHD: 99.1%) | 93.3% |
| peak b-dot | 1.33×10³ T/us (1.3 kV per mm² turn) | 1.34×10³ T/us |
| peak P_B/Y | 358 | 3926 |
| spalled liner mass | 0 | 0 |
| ∇·B, energy error | 4×10⁻¹⁴, 7.9×10⁻¹³ | 4×10⁻¹⁴, 9.2×10⁻¹³ |

![FCG signals, aluminium liner](../results/fcg_compression/fcg_signals.png)

The liner yields within the first 0.1 us and stays plastic (P_B/Y in the hundreds to thousands), so near
peak field it behaves as a fluid and strength matters only early on. The copper liner carries 3.3x the
aluminium's kinetic energy and reaches twice the field. About 5.5% of the cavity flux soaks into the
aluminium liner by resistive diffusion; the ideal-MHD run loses 0.9%, which is the numerical diffusion at
this resolution. The early spikes in the on-axis field are fast magnetosonic waves from the liner focusing
on the axis (the cavity rings); by peak compression the cavity field is uniform. Energy closes to 10⁻¹² over
13 000 to 15 000 steps: the error grows linearly at about 6×10⁻¹⁷ per step, so it is accumulated round-off.

**Pulsed-power drive.** With `--capacitance-uf 200 --voltage-kv 80 --inductance-nh 15` (640 kJ) an aluminium liner
at rest (R 10-11 mm, 10 mm long, 5 T seed, strength on, 192 x 32 cells of 0.073 mm) is driven by the circuit
instead: the current peaks at 8.0 MA at 2.5 us with 109 GPa of drive pressure, the liner takes 7.2% of the bank
as kinetic energy (21% of the bank is lost in the 1 mOhm series resistance), and the axis field reaches 2020 T
at 3.44 us. Bank + grid energy closes to 10⁻¹⁴; the hydrodynamic energy error is 1.2×10⁻¹¹ after 50 440 steps
(round-off accumulation, 2.4×10⁻¹⁶ per step), and the inductance from the work done and from the liner's radius
stay within 2.4%. At turnaround the field radius is 0.50 mm, only 7 cells, against a 9.5-cell liner surface,
so that peak field is resolution-limited (`results/fcg_rlc`).

Limits: the coasting runs prescribe the liner velocity (the circuit option above replaces it with a bank, but
there is no explosive drive and no load circuit beyond the liner); the field is purely axial (no $B_\theta$), so there is no current-driven instability; the 0.1 kg/m³,
0.1 bar fill stands in for an evacuated cavity, whose Alfven speed would make the time step vanish. At
turnaround the cavity spans about 19 cells while the smeared liner surface is 16 to 17 cells wide, so the field
radius (where the cavity flux sits at the on-axis field) and the tracer radius differ by about 0.6 mm; both
are in the summary. Mixed cells in that layer use the tangent stiffened-gas closure. A thick liner must start
with $v \propto 1/r$ (incompressible): a uniform v0 makes the shell ring radially at about $\rho c v_0\,\Delta R/R$, a few GPa,
which spalled it at 0.9 us before the field mattered. The parameters are illustrative, not a specific device.

## Benchmark: high-Mach MHD Richtmyer-Meshkov instability

A Mach-5 shock hits a single-mode interface between a light gas and one ten times denser. Baroclinic
vorticity deposited at the interface drives Richtmyer-Meshkov growth, spike roll-up and mixing. A uniform
field along the shock normal ($B_x$) suppresses it: the vorticity is carried away from the interface along
field lines by Alfven waves (Wheatley, Pullin & Samtaney 2005), so the interface amplitude stays bounded.

| | Hydro (B = 0) | MHD ($B_x$ = 2.5) |
| :--- | :--- | :--- |
| Shock and interface | Mach 5, ρ₂/ρ₁ = 10, A = 0.82 (0.73 after compression) | same |
| Amplitude a(t) at t = 1.5 | 0.317, still growing | 0.064 (peak 0.092 at t ≈ 0.6), 80% below hydro |
| Interface | spike roll-up (mushroom) | bounded single mode |
| max \|ω\| at t = 1.5 (peak after impact) | 17.5 (57.8) | 11.6 (55.3) |
| Energy conservation error | 2.9 × 10⁻¹² | 1.6 × 10⁻¹² |
| h max\|∇·B\|/max\|B\| | n/a | 2.4% at shock passage, ~0.2% after |

2D, 1024 × 128 cells, single realization; no resolution study yet for this benchmark. Reproduce with
`python scripts/run_rmi_mhd.py && python scripts/plot_rmi_mhd.py`.

![RMI density and field lines](../results/rmi_mhd/rmi_density_fieldlines.gif)
*Log density at matching times, hydrodynamic (left) and $B_x$ = 2.5 (right); white lines are magnetic field
lines, the cyan line is the interface (heavy fraction 0.5).*

### Running it

```
python scripts/run_rmi_mhd.py            # configs/rmi_mhd.json: hydro and B_x = 2.5, 1024 x 128, ~20 min
python scripts/run_rmi_mhd.py --quick    # 256 x 32 check, ~1 min (results/rmi_mhd_quick)
python scripts/plot_rmi_mhd.py           # PNG/GIF into results/rmi_mhd
python main.py --test rmi_mhd            # smoke test
```

The set-up is in `aegis/problems/rmi_mhd.py`; the shock travels in +x and the interface is
x(y) = x0 + eta0 cos(k y). Jumps come from the Rankine-Hugoniot conditions, and the shock-interface
interaction is solved exactly in 1D for the Richtmyer and Meyer-Blewett reference growth rates. With $B_x$,
the incident, reflected and transmitted shocks must all be fast MHD shocks, so B0 above ~3.4 is rejected at
these parameters. Each case writes `diagnostics.csv`, `summary.json`, `frames.npz` and VTK frames
(`vtk/frame_NNNN.vti`, `rmi.pvd` for ParaView) to `results/rmi_mhd/<case>/`. The VTK frames and
`frames.npz` (about 140 MB per case) are not tracked in git.
