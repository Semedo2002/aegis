# Validation against data

Tools that compare simulations with measured or digitized data, and the open experimental data bundled with the code. For the analytic verification tests see [verification.md](verification.md).

## Open experimental data and benchmarks

`aegis/experimental_suite.py` bundles open, citable experimental data and runs the solver against it:
- **Bundled data:** shock Hugoniots (shock velocity against particle velocity) of copper (145 shots), nickel (19),
  liquid argon (13), toluene (18), serpentine (13) and pyrolusite (16), every dataset that repository holds. They come from Marsh (ed.), *LASL Shock Hugoniot Data* (University of
  California Press, 1980), as transcribed in LLNL's [BALSCD](https://github.com/llnl/BALSCD) repository (MIT
  licence; its notice files sit next to the data in `aegis/data/experimental/`). Each file's SHA-256 is checked
  on load.
- **Benchmark:** `hugoniot_benchmark()` runs symmetric plate impacts with the solver and the generated Cu table
  at a set of particle velocities, measures the shock speed from the front's motion, and reports RMS and
  $\chi^2_\nu$ against the data (the data carry no error bars, so a 2% sigma is assumed and stated).
  `examples/shot_benchmark.py` writes `results/shot_benchmark/shot_benchmark_comparison.png` and `summary.json`:
  10 impacts against 143 shots with $u_p \le 3$ km/s, RMS 0.100 km/s (1.6%), $\chi^2_\nu$ 0.64. The residuals show the model
  Hugoniot slightly too shallow, 1-2% high below $u_p$ = 1 km/s and low above 2.5 km/s (its slope is a prediction;
  only the ambient sound speed was fitted).

![Cu Hugoniot benchmark](../results/shot_benchmark/shot_benchmark_comparison.png)
- **`python main.py --validate-all`:** every bundled record in one table (`results/validate_all/summary.json`). Where
  the code has an independent material model (Cu: the generated table, built from ambient properties and never fitted
  to these data), plate impacts are simulated and scored: Cu 143 shots, $\chi^2_\nu$ 0.67, RMS 1.6%. The other five
  materials have no model in the code and are reported as such; no parameters are fitted to make a comparison. The
  `benchmarks/literature/` records are listed with their provenance; the bundled ones are synthetic self-tests.
- **Not bundled:** no open pulsed-power shot data (B-dot, VISAR traces, x-ray core radii) in a machine-readable,
  citable form were found, so none ship with the code. Your own traces load with `load_shot()` (CSV: t, value,
  sigma) and compare with FCG / MagLIF runs through `aegis/validation.py` (`examples/experimental_shot_fitting.py`).

## Shot calibration against diagnostics

`aegis/validation.py` compares simulated observables with measured traces (VISAR free-surface velocity, B-dot
probe voltage, radiography radii; CSV with time, value, sigma): RMS error, reduced $\chi^2$, and the peak alignment
offset (the delay maximising the cross-correlation of simulation and data). Timing shifts can be fitted as
nuisance parameters with a Gaussian prior from the fiducial uncertainty, and simulated signals pass through the
instruments' response (10 ns FWHM by default). A scan of one model parameter gives the calibrated value: a coarse
scan, a golden-section search inside its best bracket ($\chi^2$ is sharply peaked and not quadratic far from the
minimum), and a least-squares parabola over the whole $\chi^2$ valley, with sigma from $\Delta\chi^2 = 1$ inflated by
$\sqrt{\chi^2_\text{min}/\text{dof}}$ when the fit is worse than the errors. For a pulsed-power liner the observables come from an
FCG run with the RLC drive: VISAR is the velocity of the liner's outer surface, a B-dot probe in the return gap
sees $B_\theta = \mu_0 I/(2\pi r_p)$ and so measures dI/dt, radiography is the cavity radius.

`examples/experimental_shot_fitting.py` runs the whole chain. Without data files it first makes a synthetic shot
(clearly labelled as such in every output): an FCG run at a hidden series inductance of 16.2 nH sampled like the
instruments, with Gaussian noise and timing offsets drawn from a 5 ns fiducial uncertainty. Scanning 12-22 nH
(5 points, then golden section: 23 runs plus the hidden one) it recovers 16.24 ± 0.03 nH, within 1.1 sigma of the hidden value, with
$\chi^2_\nu$ 0.81 (VISAR), 0.90 (B-dot) and 2.6 (six radiography frames), 0.89 overall. With real traces:
`--visar v.csv --bdot b.csv --radiography r.csv --param inductance_nh --range 10 25`. Two lessons from building it:
implosion timing makes $\chi^2$ so steep in the circuit inductance (about 0.1 us per nH) that a free timing shift per
diagnostic is nearly degenerate with it, so the shifts need a fiducial prior; and an observable taken from the
tracer-based radius rings at the cell-crossing frequency differently in every run, so VISAR must be the material
velocity at the surface.

![Shot calibration](../results/shot_fitting/shot_calibration_fit.png)

## Literature traces and virtual diagnostics

`aegis/validation.py` and `benchmarks/literature/` compare runs with time series digitized from papers:
- **Loader:** `load_digitized` reads a CSV with a provenance header, or HDF5. A `digitized` or `measured` trace without
  a citation and a figure is refused. Provenance stays with the trace, and goodness-of-fit tables mark synthetic
  columns.
- **Virtual diagnostics:** recorded inside a running 2D or 3D solver through `DiagnosticSet`:
  - `BdotProbe`: a coil at a point, $V = -nA\,dB/dt$;
  - `VisarProbe`: a line cut to a material surface, and the velocity there;
  - `FramingCamera`: the surface position, optionally averaged over a slit.
- **Scores:** `goodness_matrix` and `format_matrix` give $\chi^2_\nu$ and RMS per run and trace.
  `examples/validate_experimental_shots.py` runs a sweep and calibrates the scanned parameter.
- **What the library holds:** no digitized experimental traces yet, only synthetic self-test traces from a run at a
  hidden speed (recovered as 1.0405 ± 0.0007 against 1.04). This tests the tool chain, with the same model on both
  sides, and says nothing about an experiment. `benchmarks/literature/README.md` explains how to add real traces.
