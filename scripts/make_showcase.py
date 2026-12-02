"""Render the README showcase images from real solver runs (docs/assets/).

Every image is a field from an actual AEGIS-MHD run made by this script; nothing is drawn by hand.

    banner.png         Mach-5 Richtmyer-Meshkov instability (the benchmark of aegis/problems/rmi_mhd.py at
                       t = 1.5): hydrodynamic roll-up next to the same shock with a shock-normal field, which
                       holds the interface; log density and field lines, with the project name
    implosion.gif      magnetized liner implosion with a 1% mode-6 ripple, log density
    implosion.png      its last frame
    orszag_tang.png    Orszag-Tang vortex, out-of-plane current density
    liner3d.png        3D liner on an 8 degree tilted axis (examples/mtif_3d_asymmetry.py), liner surface,
                       floor slice of log density and field lines; rendered from a .vti frame with PyVista

    python scripts/make_showcase.py              # about 50 min on a Quadro P1000
    python scripts/make_showcase.py --quick      # low resolution check, about 1 min

    python examples/mtif_3d_asymmetry.py --tilts 8 --modes --vtk-case "tilt 8 deg" --no-render --out runs/tilt
    python scripts/make_showcase.py --liner3d runs/tilt/vtk_tilt_8_deg/vtk/frame_0014.vti
"""
import argparse
import contextlib
import importlib.util
import io
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
with contextlib.redirect_stdout(io.StringIO()):
    from aegis.config import Config, NVAR, iRHO, iVX, iVY, iBX, iBY, iPR
    from aegis.physics import xp, prim_to_cons, cons_to_prim
    from aegis.solver import MHDSolver, to_numpy

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

BG = "#0b0d12"
TAU = 2 * np.pi
OUT = os.path.join(ROOT, "docs", "assets")


def load_example(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, "examples", name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):
        spec.loader.exec_module(mod)
    return mod


def advance(s, t_end, frames=(), on_frame=None):
    """Step a solver to t_end, calling on_frame(W) at each requested time."""
    todo = sorted(frames)
    while s.t < t_end - 1e-12:
        dt = s.compute_dt(cons_to_prim(s.U, s.eos))
        stop = min([t for t in todo if t > s.t + 1e-12] + [t_end])
        s.dt = min(dt, stop - s.t)
        s.step_ssprk3(); s.t += s.dt; s.step += 1
        if todo and abs(s.t - todo[0]) < 1e-10:
            todo.pop(0)
            on_frame(to_numpy(cons_to_prim(s.U, s.eos)[:, s.ng:-s.ng, s.ng:-s.ng]))
    return to_numpy(cons_to_prim(s.U, s.eos)[:, s.ng:-s.ng, s.ng:-s.ng])


def save_field(arr, path, cmap, vmin, vmax, size_px):
    """Write a 2D field (x, y indexing) as a borderless image."""
    w, h = size_px
    fig = plt.figure(figsize=(w / 100, h / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
    ax.imshow(arr.T, origin="lower", cmap=cmap, vmin=vmin, vmax=vmax, interpolation="bicubic", aspect="auto")
    fig.savefig(path, facecolor=BG, dpi=100); plt.close(fig)


# --------------------------------------------------------------------------- liner implosion
def implosion(n, quick):
    demo = load_example("amr_implosion_demo")
    t_end = 0.2
    with contextlib.redirect_stdout(io.StringIO()):
        s = MHDSolver(demo.cfg_for(n, t_end))
    s.U = demo.initial(s); s.t = 0.0; s.step = 0
    nf = 12 if quick else 48
    times = list(np.linspace(t_end / nf, t_end, nf))
    frames = []
    advance(s, t_end, times, lambda W: frames.append(np.log10(W[iRHO])))
    lo, hi = -0.3, max(f.max() for f in frames)
    cmap = plt.get_cmap("inferno")
    import imageio.v2 as imageio
    px = 360 if quick else 560
    imgs = []
    for f in frames:
        g = np.clip((f - lo) / (hi - lo), 0, 1)
        rgb = (cmap(g.T[::-1])[:, :, :3] * 255).astype(np.uint8)
        idx = np.linspace(0, rgb.shape[0] - 1, px).astype(int)
        imgs.append(rgb[idx][:, idx])
    imgs += [imgs[-1]] * 12                                  # hold the last frame
    imageio.mimsave(os.path.join(OUT, "implosion.gif"), imgs, duration=0.08, loop=0)
    save_field(frames[-1], os.path.join(OUT, "implosion.png"), "inferno", lo, hi, (900, 900))
    return s.step


# --------------------------------------------------------------------------- Orszag-Tang
def orszag_tang(n):
    cfg = Config(nx=n, ny=n, x_max=1.0, y_max=1.0, t_end=0.5, cfl=0.3, mach=1.0, gamma=5 / 3, B_transverse=1.0,
                 bc_x_type="periodic", bc_y_type="periodic", powell_source=False, diag_interval=10**9,
                 snapshot_times=[])
    with contextlib.redirect_stdout(io.StringIO()):
        s = MHDSolver(cfg)
    X, Y = s.X, s.Y
    W = xp.zeros((NVAR,) + s.U.shape[1:])
    W[iRHO], W[iPR] = 25 / (36 * np.pi), 5 / (12 * np.pi)
    W[iVX], W[iVY] = -xp.sin(TAU * Y), xp.sin(TAU * X)
    B0 = 1 / np.sqrt(4 * np.pi)
    W[iBX], W[iBY] = -B0 * xp.sin(TAU * Y), B0 * xp.sin(2 * TAU * X)
    s.U = prim_to_cons(W, s.eos); s.t = 0.0; s.step = 0
    W = advance(s, 0.5)
    dx = 1.0 / n
    jz = np.gradient(W[iBY], dx, axis=0) - np.gradient(W[iBX], dx, axis=1)
    m = np.percentile(np.abs(jz), 99.5)
    cmap = LinearSegmentedColormap.from_list("j", ["#3ad7ff", "#1b4f8f", BG, "#8f2d56", "#ff9f43"])
    save_field(jz, os.path.join(OUT, "orszag_tang.png"), cmap, -m, m, (900, 900))
    return s.step


# --------------------------------------------------------------------------- RMI banner
def flux_function(Bx, By, dx, dy):
    """A_z with B_x = dA/dy, B_y = -dA/dx (exact for a divergence-free field)."""
    return np.cumsum(Bx, axis=1) * dy - np.cumsum(By[:, :1], axis=0) * dx


def rmi_case(field, B0, nx, ny):
    from aegis.problems.rmi_mhd import RMIParams, build_solver
    p = RMIParams(name=field, field=field, B0=B0, nx=nx, ny=ny, x_max=6.0, t_end=1.5)
    with contextlib.redirect_stdout(io.StringIO()):
        s, _ = build_solver(p)
    W = advance(s, p.t_end)
    return W, s.step, 6.0 / nx, 1.0 / ny


def rmi_banner(nx, ny):
    Wh, nh, dx, dy = rmi_case("none", 0.0, nx, ny)
    Wm, nm, _, _ = rmi_case("parallel", 2.5, nx, ny)
    x = (np.arange(nx) + 0.5) * dx
    lh, lm = np.log10(Wh[iRHO]), np.log10(Wm[iRHO])
    lo, hi = np.percentile(np.r_[lh.ravel(), lm.ravel()], [0.5, 99.9])

    def window(lr):                                     # 1.5 wide around the mixing zone
        g = np.abs(np.gradient(lr, axis=1)).sum(axis=1)
        xc = x[np.argmax(np.convolve(g, np.ones(len(x) // 12), "same"))]
        return max(0.0, xc - 0.75), max(0.0, xc - 0.75) + 1.5

    def tile(a):                                        # two periods in y (the problem is y-periodic)
        return np.concatenate([a, a], axis=1)

    W_px, H_px = 2200, 500
    wt, wp = 1.4, 1.5                                   # widths of the title block and each panel
    tot = wt + 2 * wp
    fig = plt.figure(figsize=(W_px / 100, H_px / 100), dpi=100, facecolor=BG)
    yy = (np.arange(2 * ny) + 0.5) * dy
    for k, (lr, W, label) in enumerate(((lh, Wh, "hydrodynamic"), (lm, Wm, "with a shock-normal field, $B_x = 2.5$"))):
        ax = fig.add_axes([(wt + k * wp) / tot, 0, wp / tot, 1]); ax.set_axis_off()
        x0, x1 = window(lr)
        ax.imshow(tile(lr).T, origin="lower", extent=(0, 6, 0, 2), cmap="magma", vmin=lo, vmax=hi,
                  interpolation="bicubic", aspect="auto")
        if k == 1:
            A = tile(flux_function(W[iBX], W[iBY], dx, dy))
            A[:, ny:] += A[:, ny - 1:ny] - A[:, ny:ny + 1] + (A[:, ny - 1:ny] - A[:, ny - 2:ny - 1])
            ax.contour(x, yy, A.T, levels=22, colors="#9fe8ff", linewidths=0.7, alpha=0.6)
        ax.set_xlim(x0, x1); ax.set_ylim(0, 2)
        if k == 0:                                      # fade into the title block
            fade = LinearSegmentedColormap.from_list("fade", [(0.043, 0.051, 0.071, 1.0), (0.043, 0.051, 0.071, 0.0)])
            ax.imshow(np.linspace(0, 1, 256)[None, :] ** 0.7, extent=(x0, x0 + 0.35, 0, 2), cmap=fade,
                      aspect="auto", zorder=3)
        ax.text(x0 + 0.04, 0.07, label, color="#e8edf5", fontsize=13, family="DejaVu Sans", alpha=0.85)
    ax = fig.add_axes([0, 0, wt / tot, 1]); ax.set_axis_off(); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0.09, 0.60, "AEGIS-MHD", color="white", fontsize=50, fontweight="bold", family="DejaVu Sans",
            va="center")
    ax.text(0.095, 0.43, "GPU magnetohydrodynamics", color="#c9d3e0", fontsize=19, family="DejaVu Sans", va="center")
    ax.text(0.095, 0.35, "for fusion, pulsed power and shocks", color="#c9d3e0", fontsize=19, family="DejaVu Sans",
            va="center")
    ax.text(0.095, 0.15, "Mach-5 Richtmyer-Meshkov instability, t = 1.5:\nlog density and magnetic field lines",
            color="#7f8ea3", fontsize=12.5, family="DejaVu Sans", va="center", linespacing=1.5)
    fig.savefig(os.path.join(OUT, "banner.png"), facecolor=BG, dpi=100); plt.close(fig)
    return nh + nm


# --------------------------------------------------------------------------- 3D liner
def liner3d(vti, periods=2):
    import pyvista as pv
    pv.OFF_SCREEN = True
    g = pv.read(vti).cell_data_to_point_data()
    parts = []
    for k in range(periods):                            # z is periodic with period 1: stack periods
        h = g.copy(); h.origin = (g.origin[0], g.origin[1], g.origin[2] + k); parts.append(h)
    col = parts[0].merge(parts[1:]) if periods > 1 else g
    col["logrho"] = np.log10(np.maximum(col["rho"], 1e-6))
    H = float(periods)
    pl = pv.Plotter(off_screen=True, window_size=(1200, 1200))
    pl.set_background(BG)
    liner = col.contour([0.5], scalars="liner")         # liner surface, one quadrant cut away
    cut = liner.clip_box((0, 1.1, -1.1, 0, -0.1, H + 0.1), invert=True)
    pl.add_mesh(cut, color="#c8743a", smooth_shading=True, specular=0.8, specular_power=30, diffuse=0.8, ambient=0.18)
    sl = col.slice(normal="z", origin=(0, 0, 0.02))     # floor slice of log density, cropped to a disc
    sl["r"] = np.hypot(sl.points[:, 0], sl.points[:, 1])
    sl = sl.clip_scalar(scalars="r", value=0.98)
    pl.add_mesh(sl, scalars="logrho", cmap="inferno", clim=(-0.3, 1.9), show_scalar_bar=False)
    th = np.linspace(0, TAU, 10, endpoint=False)        # field lines seeded on two rings, coloured by |B|
    pts = np.concatenate([np.c_[r * np.cos(th + r), r * np.sin(th + r), np.full_like(th, 0.03)]
                          for r in (0.1, 0.24)] + [np.array([[0.0, 0.0, 0.03]])])
    lines = col.streamlines_from_source(pv.PolyData(pts), vectors="B", max_length=4 * H,
                                        integration_direction="forward")
    lines["Bmag"] = np.linalg.norm(lines["B"], axis=1)
    pl.add_mesh(lines.tube(radius=0.006), scalars="Bmag", cmap="cool", show_scalar_bar=False, opacity=0.95)
    pl.camera_position = [(3.0, -3.6, 0.55 * H + 2.4), (0, 0, 0.5 * H + 0.05), (0, 0, 1)]
    pl.camera.zoom(1.12)
    pl.enable_anti_aliasing("ssaa")
    pl.screenshot(os.path.join(OUT, "liner3d.png"))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--liner3d", metavar="VTI", help="only render liner3d.png from this 3D frame")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    if a.liner3d:
        liner3d(a.liner3d)
        return
    jobs = [("rmi_banner", lambda: rmi_banner(*((288, 48) if a.quick else (1152, 192)))),
            ("implosion", lambda: implosion(96 if a.quick else 512, a.quick)),
            ("orszag_tang", lambda: orszag_tang(96 if a.quick else 512))]
    for name, job in jobs:
        t0 = time.time()
        steps = job()
        print(f"{name}: {steps} steps, {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
