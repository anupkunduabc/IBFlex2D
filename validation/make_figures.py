"""Figures for the CPC paper (reads validation/runs/*). Run from the repository root:
    python validation/make_figures.py setup fsi2 lockin flowfield shapes flag
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, Polygon, FancyArrowPatch

from ibflex2d import Config, Simulation

R = "validation/runs"
OUT = "validation/figures"
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm"})


def load(run):
    p = os.path.join(R, run)
    s = json.load(open(os.path.join(p, "summary.json")))
    H = np.loadtxt(os.path.join(p, "history.csv"), delimiter=",", skiprows=1)
    return s, H


# ------------------------------------------------------------------ Fig. 1: set-up and markers
def fig_setup():
    fig = plt.figure(figsize=(7.0, 3.3))
    ax = fig.add_axes([0.06, 0.50, 0.92, 0.46])
    Lx, Ly, xc, yc, Rc, L, h = 2.5, 0.41, 0.2, 0.2, 0.05, 0.35, 0.02
    ax.add_patch(Rectangle((0, 0), Lx, Ly, fill=False, lw=1.0))
    ax.add_patch(Circle((xc, yc), Rc, fc="0.75", ec="k", lw=0.8))
    xr = xc + np.sqrt(Rc ** 2 - (h / 2) ** 2)
    ax.add_patch(Rectangle((xr, yc - h / 2), L, h, fc="0.25", ec="k", lw=0.6))
    yy = np.linspace(0.02, Ly - 0.02, 7)
    prof = 6 * yy * (Ly - yy) / Ly ** 2
    for y, U in zip(yy, prof):
        ax.add_patch(FancyArrowPatch((-0.02 - 0.12 * U, y), (-0.02, y), arrowstyle="-|>", mutation_scale=6, lw=0.7))
    ax.text(-0.17, Ly + 0.03, "parabolic inflow $\\times\\,[1+K\\sin(2\\pi f t)]$", fontsize=8)
    ax.text(Lx - 0.02, Ly + 0.03, "convective outflow", ha="right", fontsize=8)
    ax.text(Lx / 2, -0.06, "no-slip walls", ha="center", fontsize=8)
    ax.annotate("", (0, -0.12), (Lx, -0.12), arrowprops=dict(arrowstyle="<->", lw=0.6))
    ax.text(Lx / 2, -0.17, "$L_x = 2.5$ m", ha="center", fontsize=8)
    ax.annotate("", (Lx + 0.04, 0), (Lx + 0.04, Ly), arrowprops=dict(arrowstyle="<->", lw=0.6))
    ax.text(Lx + 0.06, Ly / 2, "0.41 m", va="center", fontsize=8)
    ax.annotate("elastic plate $0.35\\times0.02$ m", (xr + 0.2, yc + h / 2), (xr + 0.45, yc + 0.13),
                fontsize=8, arrowprops=dict(arrowstyle="-", lw=0.5))
    ax.annotate("cylinder $D = 0.1$ m", (xc, yc - Rc), (xc + 0.15, yc - 0.15), fontsize=8,
                arrowprops=dict(arrowstyle="-", lw=0.5))
    ax.add_patch(Rectangle((0.48, 0.15), 0.15, 0.10, fill=False, ls="--", lw=0.6))
    ax.set_xlim(-0.2, Lx + 0.2); ax.set_ylim(-0.2, Ly + 0.08); ax.set_aspect("equal"); ax.axis("off")
    ax.text(-0.2, Ly + 0.10, "(a)", fontsize=9, weight="bold")

    # zoom: grid, markers and enclosed fluid, from the actual solver objects (ny = 128)
    bx = fig.add_axes([0.06, 0.02, 0.55, 0.45])
    sim = Simulation(Config(ny=128, progress_every=0, T_end=0.01))
    P, own, Lm = sim.markers(sim.X)
    x0, x1, y0, y1 = 0.48, 0.63, 0.165, 0.235
    for x in sim.xu[(sim.xu > x0 - 0.01) & (sim.xu < x1 + 0.01)]:
        bx.plot([x, x], [y0, y1], color="0.85", lw=0.4)
    for y in sim.yv[(sim.yv > y0 - 0.01) & (sim.yv < y1 + 0.01)]:
        bx.plot([x0, x1], [y, y], color="0.85", lw=0.4)
    bx.add_patch(Rectangle((sim.x_root, yc - h / 2), L, h, fc="0.9", ec="none"))
    m = (P[:, 0] > x0) & (P[:, 0] < x1)
    bx.plot(P[m, 0], P[m, 1], "o", ms=2.2, color="#c0392b", label="surface markers")
    mc = (sim.X[:, 0] > x0) & (sim.X[:, 0] < x1)
    bx.plot(sim.X[mc, 0], sim.X[mc, 1], "s", ms=1.8, color="#1f4e79", label="beam nodes")
    tipm = own == sim.Ns - 1
    bx.set_xlim(x0, x1); bx.set_ylim(y0, y1); bx.set_aspect("equal")
    bx.set_xticks([]); bx.set_yticks([])
    bx.legend(loc="upper left", fontsize=7, frameon=True, ncol=2)
    bx.text(x0 + 0.002, y0 + 0.003, f"grid {sim.nx}$\\times${sim.cfg.ny}, $\\Delta x$ = {1e3 * sim.dx:.2f} mm; "
            f"{sim.Ns} nodes, {len(Lm)} markers", fontsize=7)
    fig.text(0.06, 0.47, "(b)", fontsize=9, weight="bold")

    cx = fig.add_axes([0.66, 0.06, 0.32, 0.38])
    xt = sim.X[-1, 0]
    for x in sim.xu[(sim.xu > xt - 0.02) & (sim.xu < xt + 0.02)]:
        cx.plot([x, x], [yc - 0.02, yc + 0.02], color="0.85", lw=0.4)
    for y in sim.yv[(sim.yv > yc - 0.02) & (sim.yv < yc + 0.02)]:
        cx.plot([xt - 0.02, xt + 0.02], [y, y], color="0.85", lw=0.4)
    cx.add_patch(Rectangle((xt - 0.03, yc - h / 2), 0.03, h, fc="0.9", ec="none"))
    cx.plot(P[:, 0], P[:, 1], "o", ms=2.6, color="#c0392b")
    cx.plot(P[tipm, 0], P[tipm, 1], "o", ms=2.6, color="#e67e22")
    cx.plot(sim.X[:, 0], sim.X[:, 1], "s", ms=2.2, color="#1f4e79")
    cx.set_xlim(xt - 0.02, xt + 0.012); cx.set_ylim(yc - 0.018, yc + 0.018); cx.set_aspect("equal")
    cx.set_xticks([]); cx.set_yticks([])
    cx.set_title("plate tip: tip-face markers", fontsize=7)
    fig.text(0.66, 0.47, "(c)", fontsize=9, weight="bold")
    fig.savefig(os.path.join(OUT, "fig1_setup.pdf")); fig.savefig(os.path.join(OUT, "fig1_setup.png"), dpi=200)


if __name__ == "__main__":
    import sys
    which = sys.argv[1:] or ["setup"]
    if "setup" in which:
        fig_setup()


# ------------------------------------------------------------------ Fig. 2: FSI2 validation
def fig_fsi2():
    fig = plt.figure(figsize=(7.0, 4.6))
    ax1 = fig.add_axes([0.09, 0.62, 0.40, 0.33])
    ax2 = fig.add_axes([0.58, 0.62, 0.40, 0.33])
    for run, col, lab in (("FSI2_ny128", "#1f77b4", "$780\\times128$"), ("FSI2_ny160", "#d62728", "$976\\times160$")):
        s, H = load(run)
        x0 = s["meta"]["x_tip0"]
        ax1.plot(H[:, 0], 1e3 * (H[:, 2] - 0.2), color=col, lw=0.8, label=lab)
        ax2.plot(H[:, 0], 1e3 * (H[:, 1] - x0), color=col, lw=0.8, label=lab)
    for v in (1.23 + 80.6, 1.23 - 80.6):
        ax1.axhline(v, color="k", ls="--", lw=0.7)
    for v in (-14.58 + 12.44, -14.58 - 12.44):
        ax2.axhline(v, color="k", ls="--", lw=0.7)
    for a, yl in ((ax1, "tip $u_y$ [mm]"), (ax2, "tip $u_x$ [mm]")):
        a.set_xlim(10, 15); a.set_xlabel("$t$ [s]"); a.set_ylabel(yl); a.grid(alpha=0.3)
    ax1.legend(fontsize=7, loc="lower left", ncol=2)
    ax1.text(10.1, 88, "dashed: Turek & Hron (2006), mean $\\pm$ amplitude", fontsize=6.5)
    ax1.set_ylim(-100, 100)
    fig.text(0.01, 0.96, "(a)", weight="bold"); fig.text(0.50, 0.96, "(b)", weight="bold")
    # vorticity snapshot at the maximum upward deflection
    d = np.load(os.path.join(R, "FSI2_ny128", "fields.npz"), allow_pickle=True)
    meta = json.loads(str(d["meta"])); c = meta["config"]
    t, uv, plate, solid = d["t"], d["uv"].astype(np.float32), d["plate"], d["solid"]
    k = int(np.argmax(plate[:, -1, 1]))
    nx, ny = uv.shape[2], uv.shape[3]
    dx, dy = c["Lx"] / nx, c["Ly"] / ny
    w = np.gradient(uv[k, 1], dx, axis=0) - np.gradient(uv[k, 0], dy, axis=1)
    w[solid] = np.nan
    ax3 = fig.add_axes([0.09, 0.08, 0.80, 0.40])
    im = ax3.imshow(w.T, origin="lower", extent=(0, c["Lx"], 0, c["Ly"]), cmap="RdBu_r", vmin=-60, vmax=60)
    ax3.add_patch(Circle((c["xc"], c["yc"]), c["R"], fc="0.7", ec="k", lw=0.5))
    X = plate[k].astype(float)
    tv = np.gradient(X, axis=0); tv /= np.linalg.norm(tv, axis=1)[:, None]
    nv = np.stack([-tv[:, 1], tv[:, 0]], 1)
    ax3.add_patch(Polygon(np.vstack([X + 0.5 * c["h"] * nv, (X - 0.5 * c["h"] * nv)[::-1]]), fc="k", ec="none"))
    ax3.set_xlim(0, 1.6); ax3.set_xlabel("$x$ [m]"); ax3.set_ylabel("$y$ [m]")
    cb = fig.colorbar(im, ax=ax3, fraction=0.025, pad=0.03); cb.set_label("$\\omega_z$ [s$^{-1}$]")
    ax3.set_title(f"vorticity at maximum tip deflection, $t$ = {t[k]:.2f} s ($780\\times128$)", fontsize=8)
    fig.text(0.01, 0.49, "(c)", weight="bold")
    fig.savefig(os.path.join(OUT, "fig2_fsi2.pdf")); fig.savefig(os.path.join(OUT, "fig2_fsi2.png"), dpi=200)


# ------------------------------------------------------------------ Fig. 3: pulsatile lock-in
def fig_lockin():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.4), gridspec_kw=dict(width_ratios=[2, 1]))
    for run, col, lab in (("FSI2_ny128_T25", "0.4", "steady"), ("K17-lockin_ny128", "#c0392b", "$K=0.4$, $St_f=0.4$")):
        s, H = load(run)
        m = H[:, 0] > H[-1, 0] - 6.0
        y = H[m, 2] - 0.2
        t0 = H[m, 0][0]
        a1.plot(H[m, 0] - t0, y / 0.1, color=col, lw=0.8, label=lab)
        yy = y - y.mean(); dt = np.median(np.diff(H[m, 0]))
        Y = np.abs(np.fft.rfft(yy * np.hanning(len(yy)))); f = np.fft.rfftfreq(len(yy), dt)
        a2.plot(f * 0.1 / 1.0, Y / Y.max(), color=col, lw=0.9, label=lab)
    a1.set_xlabel("$t-t_0$ [s]"); a1.set_ylabel("$Y_{tip}/D$"); a1.grid(alpha=0.3); a1.legend(fontsize=7, ncol=2, loc="lower left")
    a1.set_ylim(-1.2, 1.2)
    a2.set_xlim(0, 0.8); a2.set_xlabel("$fD/\\bar U$"); a2.set_ylabel("normalised spectrum"); a2.grid(alpha=0.3)
    a2.axvline(0.4, color="#c0392b", ls=":", lw=0.8); a2.text(0.41, 0.85, "$St_f$", fontsize=7, color="#c0392b")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig3_lockin.pdf")); fig.savefig(os.path.join(OUT, "fig3_lockin.png"), dpi=200)


# ------------------------------------------------------------------ helpers for the flow-field figures
def _fields(run):
    d = np.load(os.path.join(R, run, "fields.npz"), allow_pickle=True)
    c = json.loads(str(d["meta"]))["config"]
    return d, c


def _vort(uv, c):
    nx, ny = uv.shape[1], uv.shape[2]
    dx, dy = c["Lx"] / nx, c["Ly"] / ny
    return np.gradient(uv[1].astype(float), dx, axis=0) - np.gradient(uv[0].astype(float), dy, axis=1)


def _outline(X, h):
    X = X.astype(float)
    tv = np.gradient(X, axis=0); tv /= np.linalg.norm(tv, axis=1)[:, None]
    nv = np.stack([-tv[:, 1], tv[:, 0]], 1)
    return np.vstack([X + 0.5 * h * nv, (X - 0.5 * h * nv)[::-1]])


def _bodies(ax, c, X):
    ax.add_patch(Circle((c["xc"], c["yc"]), c["R"], fc="0.75", ec="k", lw=0.5, zorder=5))
    ax.add_patch(Polygon(_outline(X, c["h"]), fc="k", ec="none", zorder=6))


# ------------------------------------------------------------------ Fig. 4: FSI2 flow field over one cycle
def fig_flowfield():
    d, c = _fields("FSI2_ny128")
    t, uv, plate, solid, P = d["t"], d["uv"], d["plate"], d["solid"], d["p"]
    nx, ny = uv.shape[2], uv.shape[3]
    dx, dy = c["Lx"] / nx, c["Ly"] / ny
    xg = (np.arange(nx) + 0.5) * dx; yg = (np.arange(ny) + 0.5) * dy
    xmax = 1.25; ix = int(xmax / dx) + 1
    T = 1.0 / json.load(open(os.path.join(R, "FSI2_ny128", "summary.json")))["stats"]["uy"]["f"]
    y = plate[:, -1, 1].astype(float)
    # last full cycle: start at the last-but-one maximum of the tip displacement
    nT = int(round(T / (t[1] - t[0])))
    k0 = len(y) - 1 - nT - int(np.argmax(y[::-1][nT:2 * nT]))
    ks = [k0 + int(round(q * T / (t[1] - t[0]))) for q in (0, 0.25, 0.5, 0.75)]
    labels = ["$t/T=0$ (tip at top)", "$t/T=1/4$", "$t/T=1/2$ (tip at bottom)", "$t/T=3/4$"]
    U = c["U_mean"]
    fig, axs = plt.subplots(4, 2, figsize=(7.0, 6.4), sharex=True, sharey=True)
    lv_w = np.linspace(-60, 60, 25)
    lv_p = np.r_[np.linspace(-3.0, 0.0, 19)[:-1], np.linspace(0.0, 2.0, 13)]
    from matplotlib.colors import TwoSlopeNorm
    pnorm = TwoSlopeNorm(vmin=-3.0, vcenter=0.0, vmax=2.0)
    for r, k in enumerate(ks):
        u, v = uv[k, 0].astype(float), uv[k, 1].astype(float)
        w = _vort(uv[k], c); w[solid] = np.nan
        pr = P[k].astype(float)
        pref = pr[int(0.05 / dx), :].mean()                        # free-stream reference just behind the inlet
        cp = 2 * (pr - pref) / U ** 2; cp[solid] = np.nan
        a, b = axs[r]
        cw = a.contourf(xg[:ix], yg, np.clip(w[:ix], -60, 60).T, levels=lv_w, cmap="RdBu_r", extend="both")
        cpp = b.contourf(xg[:ix], yg, np.clip(cp[:ix], -3.0, 2.0).T, levels=lv_p, cmap="PuOr_r", norm=pnorm, extend="both")
        b.streamplot(xg[:ix], yg, u[:ix].T, v[:ix].T, density=(2.2, 0.8), color="0.15", linewidth=0.35,
                     arrowsize=0.45, broken_streamlines=True)
        for ax in (a, b):
            _bodies(ax, c, plate[k])
            ax.set_aspect("equal"); ax.set_xlim(0, xmax); ax.set_ylim(0, c["Ly"])
            ax.tick_params(labelsize=7)
        a.text(0.012, 0.9, labels[r] + f", $t$ = {t[k]:.2f} s", transform=a.transAxes, fontsize=6.5,
               bbox=dict(fc="white", ec="none", alpha=0.75, pad=1.0), zorder=10)
        a.set_ylabel("$y$ [m]", fontsize=7)
    for ax in axs[-1]:
        ax.set_xlabel("$x$ [m]", fontsize=7)
    axs[0, 0].set_title("vorticity $\\omega_z$", fontsize=8)
    axs[0, 1].set_title("pressure coefficient $C_p$ and instantaneous streamlines", fontsize=8)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.95, bottom=0.15, wspace=0.06, hspace=0.08)
    ca = fig.add_axes([0.10, 0.07, 0.36, 0.014]); cb = fig.colorbar(cw, cax=ca, orientation="horizontal")
    cb.set_label("$\\omega_z$ [s$^{-1}$]", fontsize=7); cb.set_ticks([-60, -30, 0, 30, 60]); cb.ax.tick_params(labelsize=6.5)
    cb2 = fig.colorbar(cpp, cax=fig.add_axes([0.58, 0.07, 0.36, 0.014]), orientation="horizontal")
    cb2.set_label("$C_p = 2(p-p_\\infty)/(\\rho_f\\bar U^2)$", fontsize=7); cb2.set_ticks([-3, -2, -1, 0, 1, 2])
    cb2.ax.tick_params(labelsize=6.5)
    fig.savefig(os.path.join(OUT, "fig4_flowfield.pdf")); fig.savefig(os.path.join(OUT, "fig4_flowfield.png"), dpi=200)


# ------------------------------------------------------------------ Fig. 5: plate shapes and wakes, steady vs pulsatile
def fig_shapes_wake():
    fig = plt.figure(figsize=(7.0, 5.0))
    runs = (("FSI2_ny128", "steady inflow"), ("K17-lockin_ny128", "pulsatile inflow, $K=0.4$, $St_f=0.4$ (lock-in)"))
    # (a) plate centre lines over one cycle, coloured by phase, and the tip trajectory
    for i, (run, lab) in enumerate(runs):
        d, c = _fields(run)
        t, plate = d["t"], d["plate"].astype(float)
        f = json.load(open(os.path.join(R, run, "summary.json")))["stats"]["uy"]["f"]
        nT = int(round(1.0 / f / (t[1] - t[0])))
        if i == 1:
            nT *= 2                                    # forcing period = 2 plate periods: show one full forcing cycle
        ax = fig.add_axes([0.085 + 0.42 * i, 0.60, 0.38, 0.33])
        ks = np.arange(len(t) - nT, len(t))
        cmap = plt.get_cmap("twilight")
        for j, k in enumerate(ks):
            X = plate[k]
            ax.plot(1e3 * (X[:, 0] - X[0, 0]), 1e3 * (X[:, 1] - c["yc"]), color=cmap(j / len(ks)), lw=0.7)
        ax.plot(1e3 * (plate[ks, -1, 0] - plate[0, 0, 0]), 1e3 * (plate[ks, -1, 1] - c["yc"]), color="k", lw=0.8, ls=":")
        ax.set_xlim(0, 400); ax.set_ylim(-110, 110); ax.set_aspect("equal")
        ax.set_xlabel("$x - x_{root}$ [mm]", fontsize=7); ax.tick_params(labelsize=7)
        if i == 0:
            ax.set_ylabel("$y - y_c$ [mm]", fontsize=7)
        else:
            ax.set_yticklabels([])
        ax.set_title(("steady inflow, one plate cycle" if i == 0 else "pulsatile inflow (lock-in), one forcing cycle"), fontsize=7)
        ax.text(-0.02 if i else -0.12, 1.04, "(%s)" % "ab"[i], transform=ax.transAxes, weight="bold", fontsize=9)
    sm = plt.cm.ScalarMappable(cmap="twilight", norm=plt.Normalize(0, 1))
    cb = fig.colorbar(sm, cax=fig.add_axes([0.91, 0.62, 0.012, 0.29])); cb.set_label("phase in cycle", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    # (c, d) vorticity in the whole channel at maximum upward tip deflection
    for i, (run, lab) in enumerate(runs):
        d, c = _fields(run)
        t, uv, plate, solid = d["t"], d["uv"], d["plate"], d["solid"]
        k = int(np.argmax(plate[:, -1, 1]))
        w = _vort(uv[k], c); w[solid] = np.nan
        ax = fig.add_axes([0.085, 0.30 - 0.24 * i, 0.80, 0.21])
        im = ax.imshow(np.clip(w, -60, 60).T, origin="lower", extent=(0, c["Lx"], 0, c["Ly"]), cmap="RdBu_r",
                       vmin=-60, vmax=60, interpolation="bilinear")
        _bodies(ax, c, plate[k])
        ax.set_aspect("equal"); ax.tick_params(labelsize=7)
        ax.set_ylabel("$y$ [m]", fontsize=7)
        if i == 1:
            ax.set_xlabel("$x$ [m]", fontsize=7)
        else:
            ax.set_xticklabels([])
        ax.text(0.005, 0.86, f"({'cd'[i]}) {lab}, $t$ = {t[k]:.2f} s", transform=ax.transAxes, fontsize=7,
                bbox=dict(fc="white", ec="none", alpha=0.8, pad=1.0))
    cb = fig.colorbar(im, cax=fig.add_axes([0.91, 0.06, 0.012, 0.45])); cb.set_label("$\\omega_z$ [s$^{-1}$]", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    fig.savefig(os.path.join(OUT, "fig5_shapes_wake.pdf")); fig.savefig(os.path.join(OUT, "fig5_shapes_wake.png"), dpi=200)


# ------------------------------------------------------------------ Fig. 6: free flag in a uniform flow
def fig_flag():
    fig = plt.figure(figsize=(7.0, 4.8))
    d, c = _fields("FLAG-H07_ny384")
    t, uv, plate = d["t"], d["uv"], d["plate"]
    k = int(np.argmax(plate[:, -1, 1]))
    w = _vort(uv[k], c)
    ax = fig.add_axes([0.11, 0.52, 0.78, 0.42])
    im = ax.imshow(w.T, origin="lower", extent=(0, c["Lx"], 0, c["Ly"]), cmap="RdBu_r", vmin=-6, vmax=6)
    X = plate[k].astype(float)
    ax.plot(X[:, 0], X[:, 1], "k-", lw=1.6)
    ax.plot([c["xc"]], [c["yc"]], "ko", ms=2.5)
    ax.set_xlim(5.0, 11.5); ax.set_ylim(2.5, 5.5); ax.set_aspect("equal")
    ax.set_xlabel("$x/L$"); ax.set_ylabel("$y/L$")
    cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.02); cb.set_label("$\\omega_z L/U$")
    ax.set_title(f"vorticity at maximum tip deflection, $tU/L$ = {t[k]:.2f} ($L/\\Delta x=48$)", fontsize=8)
    fig.text(0.01, 0.95, "(a)", weight="bold")
    ax2 = fig.add_axes([0.11, 0.10, 0.78, 0.28])
    for run, col, lab in (("FLAG-H07_ny256", "0.65", "32"), ("FLAG-H07_ny384", "#1f77b4", "48"),
                          ("FLAG-H07_ny512", "#2ca02c", "64"), ("FLAG-H07_ny768", "#d62728", "96")):
        s_, H = load(run)
        ax2.plot(H[:, 0], H[:, 2] - c["yc"], color=col, lw=0.8, label=f"$L/\\Delta x$ = {lab}")
    for v in (0.35, 0.38, -0.35, -0.38):
        ax2.axhline(v, color="k", ls="--" if abs(v) == 0.35 else ":", lw=0.6)
    ax2.set_xlim(15, 30); ax2.set_ylim(-0.6, 0.6)
    ax2.set_xlabel("$tU/L$"); ax2.set_ylabel("tip $y/L$"); ax2.grid(alpha=0.3)
    ax2.legend(fontsize=6.5, ncol=4, loc="lower left")
    ax2.text(15.2, 0.47, "dashed: Huang et al. (2007); dotted: Lee et al., Goza & Colonius", fontsize=6.5)
    fig.text(0.01, 0.40, "(b)", weight="bold")
    fig.savefig(os.path.join(OUT, "fig6_flag.pdf")); fig.savefig(os.path.join(OUT, "fig6_flag.png"), dpi=200)


if __name__ == "__main__":
    import sys as _s
    w = _s.argv[1:]
    if "fsi2" in w:
        fig_fsi2()
    if "lockin" in w:
        fig_lockin()
    if "flowfield" in w:
        fig_flowfield()
    if "shapes" in w:
        fig_shapes_wake()
    if "flag" in w:
        fig_flag()
