"""Animate stored fields: vorticity with the plate drawn to scale, and the tip displacement.

Run a case with stored fields first, then animate them (needs ffmpeg):

    python -m ibflex2d run FSI2 --set T_end=13.5 --set field_dt=0.02 --set field_from=10.5 --out results/fsi2
    python examples/animate.py results/fsi2/fields.npz fsi2.mp4

    python -m ibflex2d run FLAG-H07 --set field_dt=0.05 --set field_from=20 --out results/flag
    python examples/animate.py results/flag/fields.npz flag.mp4 --xlim 4.5 11 --ylim 2 6

Options: --fps N (default 20), --xlim X0 X1 and --ylim Y0 Y1 (crop), --vmax W (colour limit).
"""
import argparse
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.animation import FFMpegWriter  # noqa: E402


def outline(X, h):
    """plate outline of thickness h around the centre line X (drawn to scale)"""
    tv = np.gradient(X, axis=0)
    tv /= np.linalg.norm(tv, axis=1)[:, None]
    nv = np.stack([-tv[:, 1], tv[:, 0]], 1)
    return np.vstack([X + 0.5 * h * nv, (X - 0.5 * h * nv)[::-1]])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("src", nargs="?", default="results/FSI2_ny128/fields.npz")
    ap.add_argument("dst", nargs="?", default="animation.mp4")
    ap.add_argument("--fps", type=int, default=20)
    ap.add_argument("--xlim", type=float, nargs=2, default=None)
    ap.add_argument("--ylim", type=float, nargs=2, default=None)
    ap.add_argument("--vmax", type=float, default=None)
    a = ap.parse_args(argv)

    d = np.load(a.src, allow_pickle=True)
    meta = json.loads(str(d["meta"]))
    cfg = meta["config"]
    t, uv, plate, solid = d["t"], d["uv"].astype(np.float32), d["plate"], d["solid"]
    nx, ny = uv.shape[2], uv.shape[3]
    dx, dy = cfg["Lx"] / nx, cfg["Ly"] / ny
    cylinder = cfg.get("body", "cylinder") == "cylinder"
    thick = cfg.get("thick", True)
    unit = "m" if cylinder else "L"
    tunit = "s" if cylinder else "L/U"

    def vorticity(u, v):
        w = np.gradient(v, dx, axis=0) - np.gradient(u, dy, axis=1)
        w[solid] = np.nan
        return w

    xlim = a.xlim or (0.0, cfg["Lx"])
    ylim = a.ylim or (0.0, cfg["Ly"])
    aspect_w = (xlim[1] - xlim[0]) / (ylim[1] - ylim[0])
    fig = plt.figure(figsize=(11, 11 / aspect_w * 0.95 + 2.3), dpi=110)
    gs = fig.add_gridspec(2, 1, height_ratios=[11 / aspect_w, 1.6], hspace=0.35)
    ax = fig.add_subplot(gs[0])
    axt = fig.add_subplot(gs[1])

    w0 = vorticity(uv[0, 0], uv[0, 1])
    lim = a.vmax or 0.4 * np.nanmax(np.abs(w0))
    im = ax.imshow(w0.T, origin="lower", extent=(0, cfg["Lx"], 0, cfg["Ly"]), cmap="RdBu_r",
                   vmin=-lim, vmax=lim, interpolation="bilinear")
    if cylinder:
        ax.add_patch(plt.Circle((cfg["xc"], cfg["yc"]), cfg["R"], color="0.55", zorder=3))
    if thick:
        body = plt.Polygon(np.zeros((4, 2)), closed=True, color="k", zorder=4)
        ax.add_patch(body)
    else:
        (body,) = ax.plot([], [], "k-", lw=2.5, zorder=4)
        ax.plot([cfg["xc"]], [cfg["yc"]], "o", color="k", ms=4, zorder=5)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel(f"x [{unit}]")
    ax.set_ylabel(f"y [{unit}]")
    fig.colorbar(im, ax=ax, label="vorticity [1/s]" if cylinder else "vorticity [U/L]",
                 fraction=0.025, pad=0.01)
    ttl = ax.set_title("")

    has_plate = plate.size > 0
    if has_plate:
        y0 = cfg["yc"]
        tip = np.array([p[-1, 1] - y0 for p in plate])
        scale, lab = (1e3, "tip $u_y$ [mm]") if cylinder else (1.0, "tip $y$ [L]")
        axt.plot(t, scale * tip, color="0.75", lw=1)
        (trace,) = axt.plot([], [], color="C0", lw=1.6)
        (dot,) = axt.plot([], [], "o", color="C3", ms=5)
        axt.set_xlim(t[0], t[-1])
        axt.set_xlabel(f"t [{tunit}]")
        axt.set_ylabel(lab)
        axt.grid(alpha=0.3)
    else:
        axt.axis("off")

    writer = FFMpegWriter(fps=a.fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-preset", "veryfast",
                                   "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2"])
    with writer.saving(fig, a.dst, dpi=110):
        for k in range(len(t)):
            im.set_data(vorticity(uv[k, 0], uv[k, 1]).T)
            if has_plate:
                if thick:
                    body.set_xy(outline(plate[k], cfg["h"]))
                else:
                    body.set_data(plate[k][:, 0], plate[k][:, 1])
                trace.set_data(t[: k + 1], scale * tip[: k + 1])
                dot.set_data([t[k]], [scale * tip[k]])
            ttl.set_text(f"t = {t[k]:.2f} {tunit}")
            writer.grab_frame()
    print("saved", a.dst)


if __name__ == "__main__":
    main()
