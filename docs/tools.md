# Geometry, monitoring and visualization

## CAD geometry on the grid (volume fractions, immersed walls)

`aegis/cad_importer.py` puts CAD solids straight onto the solver grid, with no mesh generation:
- **Formats:** `.stl` (ASCII or binary) is read natively. `.step` / `.stp` / `.iges` / `.igs` are triangulated
  through gmsh's OpenCASCADE kernel (`pip install aegis-mhd[cad]`).
- **Volume fractions and apertures:** by ray columns. Each ray along a grid axis crosses the surface at exactly
  computed points, and sorted crossings pair into inside intervals (parity, so orientation does not matter):
  - this is exact along the ray and a sub x sub midpoint rule across it;
  - a 32³ grid reproduces a sphere's volume to 6×10⁻⁴ / 10⁻⁴ / 7×10⁻⁵ / 2.5×10⁻⁵ with 1 / 2 / 4 / 8 rays per cell
    side;
  - face apertures come from the same crossings, and wall area vectors follow by the discrete divergence theorem
    (they close to round-off).
- **Materials:** the solid fraction becomes an initial state (liner density, tracer, velocity).
  `examples/cad_liner_implosion.py` loads `examples/data/corrugated_liner.stl` (an m = 4 x k = 1 corrugated shell)
  onto a 64² x 32 grid in 0.1 s and runs the 3D MHD implosion. An optional central rod is a rigid immersed wall
  (`results/cad_liner/`).
- **Immersed rigid walls (`ImmersedWalls`, 2D and 3D Cartesian):** every HLLD face flux becomes
  a_f F + (1 - a_f) F_wall:
  - F_wall carries the pressure + Maxwell stress row of the fluid-side state and no mass, energy or induction
    flux;
  - cells with less than half fluid are solid (faces closed, no update);
  - cell volumes stay whole (a porosity-type immersed boundary, no small-cell time-step limit). The wall's normal
    and blockage are sub-cell; its position along an axis is resolved to a cell.
  - Verified: uniform states at rest stay at rest, mass and energy are conserved to round-off, ∇·B at round-off,
    and a Mach 2 shock reflecting off walls inclined at 45 and 30 degrees reaches the exact reflected pressure
    within 0.4% at 256².

## Live viewer and automatic run monitor

`aegis/agent_monitor.py` watches a run and logs alerts with suggested design changes. It is rule-based
(statistics and physics thresholds), not a learned or language model:
- **Interface modes:** the inner liner radius $R(\theta)$ on chosen slices is Fourier analysed. Each mode's growth
  rate is a least-squares fit of log|a_m| over a sliding window, using only amplitudes above 0.5% of the radius
  and fits with $R^2 \ge 0.7$. A mode growing faster than `growth_alert` or past `amp_alert` is reported; modes not
  declared as seeded are flagged as unexpected (e.g. an m = 3 wall mode from a drive asymmetry).
- **Magnetic insulation:** axial flux through the fuel (loss beyond `flux_loss_alert`) and the fuel fraction with
  Hall parameter below 1.
- **Numerical health:** energy drift in closed domains, and max |∇·B| dx / |B|.
- **Log:** alerts go to a JSON-lines file, once per kind / mode until they clear.

`scripts/server.py` runs a simulation in a background thread and streams it to a browser (standard-library HTTP,
Server-Sent Events, no web framework):
- **Each frame:** density and temperature on a slice, temperature contours and in-plane field lines traced on the
  server, and the monitor's mode table and alerts.
- **Rendering:** the page draws the slice as a colour-mapped texture with WebGPU (WGSL shader), or a 2D canvas when
  the browser has no WebGPU.
- **Presets:** `liner2d`, a liner cross-section with a seeded m = 4 corrugation and a hidden 3% m = 3 drive
  asymmetry; `cad3d`, the CAD liner of `examples/cad_liner_implosion.py`.

    python scripts/server.py                  # then open http://127.0.0.1:8765
    python scripts/server.py --preset cad3d

## 3D rendering

`aegis.io3d.Recorder` writes 3D snapshots (density, pressure, temperature, liner fraction, $\mathbf{v}$, $\mathbf{B}$, $E_r$) as VTK
ImageData with a ParaView `.pvd` series and optionally HDF5. `scripts/render_3d.py` renders them off screen with
PyVista: a ray-cast density volume, the liner isosurface with the quadrant facing the camera cut away, hot-spot
temperature contours and field lines, one PNG per frame and an MP4. `examples/mtif_3d_asymmetry.py --vtk-case
"tilt 2 deg"` records one case and renders it at the end of the run.

```
mpiexec -n 4 python scripts/mpi_check.py                       # decomposition check
python examples/mtif_3d_asymmetry.py --tilts 2 --modes --vtk-case "tilt 2 deg"
python scripts/render_3d.py results/mtif_3d_asymmetry/vtk_tilt_2_deg
python examples/experimental_shot_fitting.py                   # synthetic shot -> calibration report
python examples/amr_implosion_demo.py                          # uniform coarse / fine vs AMR
```
