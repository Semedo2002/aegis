# Material data: EOS and opacity tables

How the solver gets equations of state, opacities and ionization:

| need | source | where |
|---|---|---|
| Opacities, Z ≤ 30 (recommended) | Los Alamos TOPS tables, bundled for Al and Cu | [TOPS opacity tables](#tops-opacity-tables-z--30) |
| Opacities and ionization, any Z | open atomic-data model (NIST, CHIANTI) | [Open atomic-data model](#open-atomic-data-model) |
| Your own EOS / opacity data | SESAME ASCII or `.npz` | [Reading tables](#reading-tables-sesame-and-npz) |
| EOS without licensed data | generated free-energy tables (Al, Cu, D-T, Au, Pb) | [Generated material tables](#generated-material-tables) |

## TOPS opacity tables (Z ≤ 30)

`aegis/data/atomic/tops_al_table.npz` and `tops_cu_table.npz` hold, from the Los Alamos TOPS service:

- the grey Rosseland and Planck means and the free-electron count $Z_\text{free}$;
- 6 group means (edges 30, 100, 300 eV, 1, 3 keV);
- at TOPS's own 74 temperatures (0.5 eV to 100 keV) and 409-423 densities ($10^{-6}$ to 100 g/cc).

Use one as `fld_opacity_table` (grey FLD), `fld_mg_table` (multigroup) or with `IonizationTable`;
`tabular.tops_table_path("Al")` finds it. To make a table for another element or mixture TOPS covers
(Z = 1-30), which takes 15-30 minutes of polite requests:

```
python tools/atomic_importer.py --tops Fe                                          # grey means only
python tools/atomic_importer.py --tops Fe --tops-groups 30 100 300 1000 3000       # plus group means (inner edges, eV)
python tools/atomic_importer.py --tops "1 c 1 h"                                   # a mixture by number
```

`--tops-rho` sets the density range (g/cc), `--tops-tol` the bisection tolerance, `--mass-fraction` and
`--isotope` how a mixture is read.

**Grid.** There is no resampling. The lookup works on uneven axes (bisection in the GPU kernel), so it returns
TOPS's value at every table point (to $10^{-13}$). Densities are bisected until log-log interpolation
reproduces TOPS at the midpoint of every interval to 1% in $\kappa_R$, $\kappa_P$ and $Z_\text{free}$ at every
temperature. Those midpoints stay out of the table as held-out data. A uniform grid would need hundreds of points
per decade, because TOPS's curves have slope kinks.

**Accuracy against TOPS, through the solver's lookup** (`examples/tops_table_accuracy.py`,
[results/tops_tables/summary.md](../results/tops_tables/summary.md)):

| check | Al | Cu |
|---|---|---|
| table points | ≤ 1e-13 | ≤ 1e-13 |
| held-out midpoints | 31,228 points, max 0.99% | 30,192 points, max 1.25% |
| separate TOPS request at 37 off-grid densities × 74 temperatures | 2,738 points, max 1.64% | 2,738 points, max 1.34% |
| median error, off-grid request | 3e-5 | 3e-5 |

Every TOPS value tested is within 2%.

**Limits.**

- *Between TOPS temperatures* TOPS computes nothing (its web form refuses other temperatures), so nothing can be
  compared there. Dropping every other temperature (twice the real spacing) gives median errors of 0.4-8% and
  95th percentiles up to 40-60% below 300 eV, where ionization changes quickly. This is a property of TOPS's
  temperature grid, shared by every code that uses TOPS, and it overestimates the error at the real spacing.
- *What TOPS is:* LTE opacities from the Los Alamos ATOMIC / LEDCOP codes (Magee et al. 1995), with a plasma
  cutoff (groups reaching below the plasma frequency hold $10^{10}$ cm²/g). It is not checked against experiment
  here.
- The service's "specific densities" input is ignored by the server, so the importer uses density ranges only.
- TOPS stops at Z = 30. For Au and Pb the [model](#open-atomic-data-model) is the only path, and it is
  unbenchmarked.

## Open atomic-data model

`tools/atomic_importer.py` and `aegis/tabular.py` build multigroup opacity and ionization tables from public
data. This is the comparison model for Z ≤ 30 and the only path for Z > 30.

**Sources.**

- *NIST ASD:* ionization energies of every stage of Al, Cu, Au and Pb, and lines with $f$ values (bundled in
  `aegis/data/atomic/` with source and retrieval date; `--fetch-nist` and `--fetch-lines` work for other
  elements).
- *Los Alamos TOPS:* see [above](#tops-opacity-tables-z--30).
- *CHIANTI (Z ≤ 30):* `.elvlc` levels and `.wgfa` lines (`--chianti-lines`, downloaded on demand, about 7 MB
  for Al, not bundled), dielectronic recombination fits (`.drparams`, bundled for Al and Cu) and the coronal
  ion fractions of `chianti.ioneq` (Al and Cu rows bundled as a benchmark). $f$ values are computed from the
  $A$ values, since the files' $gf$ column is wrong by up to $10^5$ for some forbidden lines. FAC output is not
  read.

**Lines.** A screened-hydrogenic line model for every element and ion stage (Kramers oscillator strengths with
the Johnson Gaunt factor, exact for hydrogen to $10^{-3}$), plus tabulated NIST or CHIANTI lines with Boltzmann
lower levels and a level-sum partition function. Profiles: Doppler and electron-impact (Griem's semi-empirical
width) widths in a pseudo-Voigt (within 0.7% of an exact Voigt), integrated over each photon bin, so line
strength is exact on any grid.

**Ion balance** (`saha_balance`, `cr_balance`).

- Saha with ion-sphere continuum lowering and unit partition-function ratios.
- A collisional-radiative steady state (Lotz ionization, radiative recombination, three-body by detailed
  balance) that reduces to Saha at high density and to a coronal balance at low density.
- Optional dielectronic recombination: `dr="chianti"` with the bundled fits, or the Burgess General Formula,
  which reproduces ADAS's worked Ti²¹⁺ example to $10^{-4}$.
- No excitation-autoionization and no radiation field: an optically thin estimate, not a replacement for FLYCHK.

**Tables** (`build_atomic_table`, `tops_groups_to_table`): `.npz` in the `fld_mg_table` format, with
`Zbar_lte` and `Zbar_nlte`. `GroupOpacityTable` looks up all groups in one GPU kernel launch;
`IonizationTable` gives $\bar Z$ on the GPU.

**How good the model is** (`examples/atomic_vs_tops.py`, full table in
[results/atomic_lines/summary.md](../results/atomic_lines/summary.md)), against TOPS (LTE, 96 points each for Al
and Cu, 10 eV to 1 keV, $10^{-3}$ to $10^{-1}$ g/cc):

| quantity | Al | Cu |
|---|---|---|
| $\bar Z$ from NIST energies | within about 2% on average | within about 2% on average |
| Planck mean, no lines → model lines | 12x low → within about 2x | 57x low → within about 2x |
| Rosseland mean, no lines → model lines | 8x low → 4x low | 36x low → 19x low |
| coronal mean charge vs CHIANTI, no DR → CHIANTI DR | 0.32 → 0.22 | 1.09 → 0.82 |

- Complete tabulated line lists do not close the Rosseland gap (CHIANTI Al, 72k lines: 4.8x low), so what
  remains is continuum and broadening physics. Getting within 5% of TOPS needs a detailed-configuration opacity
  code, which is why the TOPS tables are the source for Z ≤ 30.
- The Burgess formula with the model's core transitions makes the coronal charge worse (0.38 Al, 1.38 Cu), so
  the default is no DR.
- For Au and Pb there is no open table or DR fit here, so their opacities (with model lines) and $\bar Z$ are
  unbenchmarked: TOPS and CHIANTI stop at Z = 30, and no open opacity table for them was found.

## Reading tables (SESAME and .npz)

`aegis/tabular.py` reads:

- SESAME ASCII files: EOS table 301; opacity tables 502 (Rosseland) and 505 (Planck), taken as $\log_{10}\kappa$
  in cm²/g against $\log_{10}\rho$ in g/cc and $\log_{10}T$ in eV, so check your library's convention;
- an SI `.npz` table: `rho`, `T`, `p`, `e`, optional `cs`, `kappa_R`, `kappa_P`.

**EOS lookup.**

- EOS tables are resampled onto a uniform $\log\rho \times \log T$ grid. Positive quantities are interpolated in
  log space, so power laws are reproduced exactly. (Opacity tables on uneven axes, such as the TOPS tables, are
  used as they are.)
- The lookup inverts $e(\rho, T)$ or $p(\rho, T)$ along $T$ at fixed $\rho$ (binary search) and interpolates
  bilinearly. $c^2$ comes from the table or from its thermodynamic derivatives. Interpolation is bilinear
  (bicubic is not implemented).
- Beyond the table, values are extrapolated from the edge interval and blended into the analytic liner law
  (Mie-Gruneisen or stiffened gas) over two grid cells, so $p(e)$ stays continuous.
- In the two-material solver the table is the liner in pure liner cells. Mixed cells keep the tangent stiffened
  gas of the volume-fraction closure (blended over a liner fraction of 0.98 to 1, with $e(p)$ an exact Newton
  inverse of $p(e)$ in the blend band).

**Command line.** Every example takes `--eos-table` (and `--eos-table-material` for a SESAME file with several
materials) and `--opacity-table` (which turns on FLD with tabulated $\kappa_R$ and $\kappa_P$). No SESAME data
ship with the code (LANL distributes them under licence). `tabular.mie_gruneisen_table` and
`tabular.ideal_gas_table` write synthetic tables, which is how this is tested.

**On the GPU.** The two-material EOS, analytic or tabulated, runs as device functions (`aegis/eos_fused.cu`).
The conversions, the face floors and the HLLD kernel evaluate $p(\rho, \varepsilon)$, $\varepsilon(\rho, p)$
and $c^2$ per cell or face inline (table search, bilinear interpolation, fallback blend and the blend-band secant
all in the thread), and every `EOS` / `TabularEOS` method on device arrays is one launch. They reproduce the
array implementation to round-off ($10^{-14}$ over a run; `AEGIS_ARRAY_EOS=1` switches back to it).
`scripts/bench_tabular.py`, a 2D Al impact on a Quadro P1000, in ms per step:

| grid | analytic MG, array EOS | table, array EOS | analytic MG, device EOS | table, device EOS | table / analytic |
|---|---|---|---|---|---|
| 64² | 70.7 | 873 (12x) | 15.7 | 15.4 | 0.98 |
| 256² | 286 | 759 (2.7x) | 70.7 | 68.8 | 0.97 |

## Generated material tables

`tools/generate_sesame.py` writes EOS and opacity tables for Al, Cu, D-T, Au and Pb without LANL data (SI
`.npz`, and SESAME ASCII 301 / 502 / 505 with `--sesame`). The default is 300 × 160 points over $10^{-4}$ to
$30\rho_0$ and up to $10^8$ K, about a minute per material; `tables/` is not committed.

```
python tools/generate_sesame.py                                   # tables/al.npz ... pb.npz
python examples/fcg_flux_compression.py --eos-table tables/al.npz --opacity-table tables/al.npz
```

Everything follows from one Helmholtz free energy, so $p$, $e$ and $c_s$ are thermodynamically consistent:

- **Cold curve:** a Vinet curve (Murnaghan-like near $\rho_0$, energy saturating at the cohesive energy in
  expansion), with the 0 K reference density and $K_0$ fitted so that $p = 0$ and the bulk sound speed equals
  the measured value at ambient conditions.
- **Ions:** a Gruneisen solid with Lindemann melting going over to an ideal gas, built so that below melting
  $p_\text{ion} = 3\Gamma\rho kT/m$ exactly.
- **Electrons:** an ideal Fermi-Dirac gas of $Z^* n_i$ free electrons (Fermi integrals by quadrature with
  exact-derivative Hermite interpolation and the Sommerfeld series) with Dirac exchange, thermal part only.
  $Z^*$ is the Thomas-Fermi ionization (More's fit), and for D-T also Saha with the binding and mixing-entropy
  terms.
- **Opacities:** Planck and Rosseland means integrated over frequency of free-free, screened-hydrogenic
  bound-free and (Rosseland) Thomson scattering.

**Checks** (`--test sesame`):

- the principal Hugoniot of Al, Cu, Au and Pb is within 2.7% of the measured $U_s$-$u_p$ fits up to
  $u_p$ = 3 km/s, which were not fitted;
- the fully ionized limit $p = (1+Z)\rho kT/m$ and the Thomson floor of $\kappa_R$ are recovered;
- thermodynamic consistency holds to $10^{-5}$;
- the solver's tabular EOS reproduces the model to about $10^{-3}$ in the compressed and hot branches.

**Limits.** These are smooth, consistent development tables, not evaluated data:

- there is no line opacity (the means are lower bounds for partially ionized mid- and high-Z matter);
- the classical ion heat capacity leaves solid D-T at 10 K with 0.036 GPa of thermal pressure at its measured
  density;
- in the expanded liquid-vapour region tension and thermal pressure nearly cancel, and the table interpolation
  error reaches several %;
- a sliver of the solid-vapour corner was raised by up to $10^{-5}$ of its row to keep $p$ and $e$ increasing
  in $T$.
