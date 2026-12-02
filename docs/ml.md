# Machine-learning extensions

Everything in `aegis/ml/` and `scripts/surrogate_optimizer.py` is an add-on. No model replaces, displaces or bypasses the
HLLD fluxes, CT or the conservation machinery, and the numerical core imports no model (`--test ml_additive`). All models are
off unless you turn them on, and each result below was measured against a baseline:

- **Sub-grid stress co-processor (`SGSCoprocessor`, `aegis/ml/fno_subgrid.py`, `examples/sgs_fno_closure.py`):** an FNO
  predicts the sub-grid stress from coarse 2D fields, trained on filtered 256² runs. It acts as a split step after the
  solver: momentum in flux form, kinetic energy exchanged with internal energy, B untouched.
  - Guard: every prediction must keep totals, positive pressure and a bound on the energy moved, or it is discarded. A
    rejected prediction leaves the state bit-identical to the solver alone.
  - Conservation with it on: mass, momentum, energy 10⁻¹⁴; ∇·B 5×10⁻¹⁵.
  - Result on a held-out flow: correlation with the true stress 0.82-0.86 (Smagorinsky 0.81-0.86), but **in coarse runs it
    makes the answer worse**: velocity error 7.7% against 7.0% for Smagorinsky and 6.7% with no model, since the scheme's own
    numerical dissipation already does this job. Do not use it for accuracy as it stands.
  - Dynamic Smagorinsky (`dynamic_smagorinsky_stress`, Germano-Lilly with a test filter, coefficient clipped at zero so
    energy only goes to the sub-grid scales): it measures C_s = 0.31 on that flow and also makes the coarse run worse
    (velocity error 7.3%). At 64² the HLLD scheme already dissipates more than the sub-grid transfer, so **no closure
    tested here beats no closure**; one that did would have to return energy (backscatter), which is exactly what an
    eddy-viscosity model with a stability clip cannot do (`results/sgs_fno/report_closures.json`).
- **Spectrometer surrogate (`aegis/ml/deeponet_rad.py`, `examples/deeponet_spectra.py`):** a DeepONet maps a $(T, \rho)$ profile
  along a 1 mm Al chord (48 zones) to the emergent spectrum in 48 groups (10 eV - 5 keV). Ground truth: the exact formal
  solution of the transfer equation with opacities from the open atomic pipeline (line model, collisional-radiative ion
  balance) and a Planck source, so lines self-absorb exactly; it is not a full non-LTE level-population calculation.
  On 1000 held-out chords (`results/deeponet_spectra/`):
  - groups within 10⁻³ of the spectrum's peak: typical error 17%, 91% within 2x, 95th percentile 2.6x (the optically thin
    estimate: 6.9x, 35%, 57000x); total power 11% (thin: 31x);
  - 22 ms against 1.5 s per 1000 chords for the exact solution on the GPU (65x). Useful as a fast first look at many
    chords; for a number to quote, use the exact solution, which is cheap here anyway.
- **Surrogate optimizer (`scripts/surrogate_optimizer.py`):** a Gaussian process with expected improvement picks the next
  solver run. Every value it trains on and reports comes from a real run.
  - Branin test function, 30 evaluations: -0.45 against -1.45 for a Latin-hypercube scan (optimum -0.40).
  - 3D corrugated liner (thickness, seed field, implosion speed), 16 runs: objective 2.478 against 2.410 for the scan, on one
    seed, so a small difference. The objective is an illustrative one. The drive is the implosion speed: a current
    waveform I(t) exists only in the 2D r-z twin.
- **Predictive AMR trigger (`aegis/ml/amr_trigger.py`, `AMRParams.trigger`, `examples/amr_instability_trigger.py`):** a small CNN
  on local $B$, $\nabla p$, $J$ and $\nabla\rho$ marks cells whose density gradient will cross the AMR threshold 5-10 steps ahead. Its cells
  are added to the flags, never removed.
  - Held-out flow, recall at equal extra flagged cells: 57% against 39% for a lowered threshold at 5%, 78% against 54% at 10%.
  - With it in AMR: mass 3×10⁻¹⁵, energy 3×10⁻¹⁵, ∇·B 2×10⁻¹⁴; about 7% more fine cells in that run.
  - Trained on more flow families (`--families`): an imploding shell with an m = 3 wall mode, a Nernst-eroded magnetised hot
    spot and a Mach ~10 blast hitting a dense bubble, plus Orszag-Tang. Recall on held-out runs at 5% extra cells (width-24 network; width 12 in brackets):

    | Flow | All families | Orszag-Tang only | Lowered threshold |
    |---|---|---|---|
    | Wall m = 3 | 0.72 (0.67) | 0.25 | 0.24 |
    | Strong shock | 0.74 (0.70) | 0.53 | 0.42 |
    | Nernst | 1.00 (0.87) | 0.54 | 1.00 |
    | Orszag-Tang | 0.44 (0.33) | 0.64 | 0.50 |

    At 10% extra cells the all-family network reaches 0.95, 0.96, 1.00 and 0.70. It ties the threshold on Nernst, whose hot spot is
    already obvious to the threshold. On Orszag-Tang it is still worse than both the threshold and the single-family network, so
    one network does not yet cover every flow. AMR with this trigger: mass 3×10⁻¹⁵, energy 2×10⁻¹⁵, ∇·B 2×10⁻¹⁴.
  - The accuracy gain from earlier refinement in a full simulation was not measured.
- **PINN inverse diagnostics (`aegis/ml/pinn_diagnostics.py`, `examples/pinn_inverse_diagnostics.py`):** a network on (r, t) fits
  outer B-dot, VISAR and framing data plus 1D ideal-MHD residuals and the known pre-shot state, to estimate unmeasured core
  fields. On a twin run with a known answer and 1% noise (`results/pinn_diagnostics/`):
  - RMS error of the core field 42% and core temperature 45%, against 50% and 67% for flux conservation and adiabatic
    heating from the same radius trace;
  - it smears the arrival of the compression front and misses the peak (0.58 against 0.84 for $B_z$). It is not an exact
    reconstruction, and it has not seen real data.
  - Error bars (`PINNEnsemble`: members from their own initialisation on bootstrap resamples with fresh noise of the stated
    sigma; NaN samples, gaps and lost channels are masked): measured on the twin, they are **not calibrated**. The truth lies
    within +-2 sigma only 14% of the time for the core field (sigma 6%, error 45%) and 72% for the temperature (sigma 180%,
    error 106%); with 40% of the VISAR samples and a third of the B-dot record lost, 15% and 49%. The members share the same
    bias (ideal 1D physics, smeared front), which no spread between them can show. Check coverage on twin runs like this one
    before using any such error bar (`results/pinn_diagnostics/ensemble_report.json`).
