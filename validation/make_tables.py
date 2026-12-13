"""Generate the LaTeX tables and number macros of the CPC paper directly from the run outputs.
Run from the repository root after validation/run_all.sh:
    python validation/make_tables.py      -> paper/numbers.tex, paper/tab_*.tex, validation/summary_table.md
"""
import glob
import json
import os
import numpy as np

R = "validation/runs"
P = "paper"
OF = "validation/openfoam"


def S(run):
    d = json.load(open(os.path.join(R, run, "summary.json")))
    assert d["status"] == "ok", run
    return d


def pm(m, a, scale=1.0, nd=2):
    return f"${m * scale:.{nd}f}\\pm{a * scale:.{nd}f}$"


macros = {}
md = []

# ---------------------------------------------------------------- cylinder (Schafer-Turek 2D-2)
rows = []
for ny in (64, 96, 128, 160):
    d = S(f"ST-2D2_ny{ny}")
    s, m = d["stats"], d["meta"]
    rows.append((f"IBFlex2D & ${m['nx']}\\times{ny}$", s["Cd_max"], s["Cl_max"], s["St"]))
    if ny == 160:
        macros.update(cylCd=f"{s['Cd_max']:.3f}", cylCl=f"{s['Cl_max']:.3f}", cylSt=f"{s['St']:.3f}")
cd_above = [100 * (r[1] / 3.24 - 1) for r in rows]          # relative to the upper end of the band
cl_vals = [r[2] for r in rows]
st_vals = [r[3] for r in rows]
macros.update(cylCdAboveMin=f"{min(cd_above):.1f}", cylCdAboveMax=f"{max(cd_above):.1f}",
              cylClMin=f"{min(cl_vals):.3f}", cylClMax=f"{max(cl_vals):.3f}",
              cylStMin=f"{min(st_vals):.3f}", cylStMax=f"{max(st_vals):.3f}")
for c, name in (("st_c", "coarse"), ("st_m", "medium"), ("st_f", "fine")):
    o = json.load(open(os.path.join(OF, f"result_{c}.json")))
    rows.append((f"OpenFOAM, {name} & {o['cells']:,} cells".replace(",", "{,}"), o["Cd_max"], o["Cl_max"], o["St"]))
with open(os.path.join(P, "tab_cylinder.tex"), "w") as f:
    for r in rows:
        f.write(f"{r[0]} & {r[1]:.3f} & {r[2]:.3f} & {r[3]:.4f} \\\\\n")
    f.write("\\midrule\nReference \\cite{SchaferTurek1996} & & 3.22--3.24 & 0.99--1.01 & 0.295--0.305 \\\\\n")
md.append("| Cylinder | Cd_max | Cl_max | St |\n|---|---|---|---|")
md += [f"| {r[0].replace('$', '').replace(chr(92) + 'times', 'x').replace('&', ',')} | {r[1]:.3f} | {r[2]:.3f} | {r[3]:.4f} |" for r in rows]

# ---------------------------------------------------------------- FSI2
fsi_runs = [("FSI2_ny128", "128", "$\\Delta t_0$", "1, 1.5", "0"),
            ("FSI2_ny160", "160", "$\\Delta t_0$", "1, 1.5", "0"),
            ("FSI2_ny128_gainhalf", "128", "$\\Delta t_0$", "0.5, 0.75", "0"),
            ("FSI2_ny128_dthalf_samegain", "128", "$\\Delta t_0/2$", "0.25, 0.75$^{a}$", "0"),
            ("FSI2_ny128_dthalf", "128", "$\\Delta t_0/2$", "1, 1.5", "0"),
            ("FSI2_ny128_dtquarter", "128", "$\\Delta t_0/4$", "1, 1.5", "0"),
            ("FSI2_ny128_dthalf_retract03", "128", "$\\Delta t_0/2$", "1, 1.5", "0.3"),
            ("FSI2_ny128_dthalf_retract05", "128", "$\\Delta t_0/2$", "1, 1.5", "0.5")]
with open(os.path.join(P, "tab_fsi2.tex"), "w") as f:
    for run, ny, dtl, gains, ret in fsi_runs:
        s = S(run)["stats"]
        f.write(f"{ny} & {dtl} & {gains} & {ret} & {pm(s['ux']['mean'], s['ux']['amp'], 1e3)} & "
                f"{pm(s['uy']['mean'], s['uy']['amp'], 1e3)} & {s['uy']['f']:.2f} & "
                f"{pm(s['drag']['mean'], s['drag']['amp'], 1, 1)} & {pm(s['lift']['mean'], s['lift']['amp'], 1, 1)} \\\\\n")
    # first-order Richardson extrapolation from dt0, dt0/2, dt0/4 (default gains)
    q = [S(r)["stats"] for r in ("FSI2_ny128", "FSI2_ny128_dthalf", "FSI2_ny128_dtquarter")]
    ex = lambda key, sub, sc=1.0: sc * (2 * q[2][key][sub] - q[1][key][sub])
    ratio = (q[0]["uy"]["amp"] - q[1]["uy"]["amp"]) / (q[1]["uy"]["amp"] - q[2]["uy"]["amp"])
    f.write(f"\\multicolumn{{4}}{{l}}{{128, extrapolated $\\Delta t\\to0$}} & "
            f"{pm(ex('ux', 'mean', 1e3), ex('ux', 'amp', 1e3))} & {pm(ex('uy', 'mean', 1e3), ex('uy', 'amp', 1e3))} & "
            f"{2 * q[2]['uy']['f'] - q[1]['uy']['f']:.2f} & {pm(ex('drag', 'mean'), ex('drag', 'amp'), 1, 1)} & -- \\\\\n")
    f.write("\\midrule\n\\multicolumn{4}{l}{Turek \\& Hron \\cite{TurekHron2006}} & $-14.58\\pm12.44$ & $1.23\\pm80.60$ & 2.00 & "
            "$208.8\\pm73.8$ & $0.9\\pm234.2$ \\\\\n")
s128, s160 = S("FSI2_ny128")["stats"], S("FSI2_ny160")["stats"]
sdt, sg, sdq = S("FSI2_ny128_dthalf")["stats"], S("FSI2_ny128_gainhalf")["stats"], S("FSI2_ny128_dtquarter")["stats"]
ssg = S("FSI2_ny128_dthalf_samegain")["stats"]
s05 = S("FSI2_ny128_dthalf_retract05")["stats"]
err = lambda a, b: 100 * (a - b) / abs(b)
uy_ex = 1e3 * ex("uy", "amp", 1.0)
macros.update(
    fsiUyAmpErr=f"{err(1e3 * s160['uy']['amp'], 80.6):+.1f}",
    fsiUyAmpErrA=f"{err(1e3 * s128['uy']['amp'], 80.6):+.1f}",
    fsiUyAmpErrEx=f"{err(uy_ex, 80.6):+.1f}",
    fsiDragMeanErrEx=f"{err(ex('drag', 'mean'), 208.83):+.1f}",
    fsiDragAmpErrEx=f"{err(ex('drag', 'amp'), 73.75):+.1f}",
    fsiUxAmpErrEx=f"{err(1e3 * ex('ux', 'amp'), 12.44):+.1f}",
    fsiUxAmpErr=f"{err(1e3 * s160['ux']['amp'], 12.44):+.1f}",
    fsiFreqErr=f"{err(s160['uy']['f'], 2.0):+.1f}",
    fsiFreqErrQ=f"{err(sdq['uy']['f'], 2.0):+.1f}",
    fsiDragMeanErr=f"{err(s160['drag']['mean'], 208.83):+.1f}",
    fsiDragAmpErr=f"{err(s160['drag']['amp'], 73.75):+.1f}",
    fsiLiftAmpErr=f"{err(s160['lift']['amp'], 234.2):+.1f}",
    fsiLiftAmpFiltErr=f"{err(s160['lift_filtered']['amp'], 234.2):+.1f}",
    fsiLiftHF=f"{100 * (1 - s160['lift_filtered']['amp'] / s160['lift']['amp']):.0f}",
    fsiGridChangeUy=f"{abs(err(s160['uy']['amp'], s128['uy']['amp'])):.1f}",
    fsiPureDtChangeUy=f"{err(ssg['uy']['amp'], s128['uy']['amp']):+.1f}",
    fsiDtChangeUy=f"{err(sdt['uy']['amp'], s128['uy']['amp']):+.1f}",
    fsiDtqChangeUy=f"{err(sdq['uy']['amp'], sdt['uy']['amp']):+.1f}",
    fsiGainChangeUy=f"{err(sg['uy']['amp'], s128['uy']['amp']):+.1f}",
    fsiRetractChangeUy=f"{err(s05['uy']['amp'], sdt['uy']['amp']):+.1f}",
    fsiRatio=f"{ratio:.1f}",
    fsiOrder=f"{np.log2(ratio):.1f}",
    # extrapolation with the observed order p: a_inf = a(dt0/4) - (a(dt0/2) - a(dt0/4)) / (ratio - 1)
    fsiUyAmpErrExP=f"{err(1e3 * (q[2]['uy']['amp'] - (q[1]['uy']['amp'] - q[2]['uy']['amp']) / (ratio - 1)), 80.6):+.1f}",
    fsiWallA=f"{S('FSI2_ny128')['meta']['wall_time_s'] / 60:.0f}",
    fsiWallB=f"{S('FSI2_ny160')['meta']['wall_time_s'] / 60:.0f}",
    fsiWallQ=f"{S('FSI2_ny128_dtquarter')['meta']['wall_time_s'] / 60:.0f}",
    fsiYtip=f"{s160['Ytip_over_D']:.2f}", fsiStp=f"{s160['Stp']:.3f}",
    fsiYtipQ=f"{sdq['Ytip_over_D']:.2f}",
    fsiYtipEx=f"{(uy_ex + 1e3 * ex('uy', 'mean')) / 100:.2f}",
    fsiUyAmpErrExRound=f"{abs(err(uy_ex, 80.6)):.0f}",
    fsiUyAmpErrRound=f"{abs(err(1e3 * s160['uy']['amp'], 80.6)):.0f}",
    fsiYtipTH=f"{(1.23 + 80.6) / 100:.2f}",
    fsiYtipErrTH=f"{err(s160['Ytip_over_D'], (1.23 + 80.6) / 100):+.1f}",
    fsiLiftFiltA=f"{s128['lift_filtered']['amp']:.1f}",
    fsiLiftFiltH=f"{sdt['lift_filtered']['amp']:.1f}",
    fsiLiftFiltQ=f"{sdq['lift_filtered']['amp']:.1f}",
)

# ---------------------------------------------------------------- Kundu et al. (2017) comparison
k17 = [("FSI2_ny160", "$\\rho_s=10$, $Re=100$ (FSI2)", 0.83, 0.19),
       ("K17-rho5_ny128", "$\\rho_s=5$, $Re=100$", 0.45, 0.23),
       ("K17-Re200_ny128", "$\\rho_s=10$, $Re=200$", 0.89, 0.20)]
with open(os.path.join(P, "tab_k17.tex"), "w") as f:
    for run, lab, Y, St in k17:
        s = S(run)["stats"]
        f.write(f"{lab} & {s['Ytip_over_D']:.2f} & {Y:.2f} & ${err(s['Ytip_over_D'], Y):+.1f}$ & "
                f"{s['Stp']:.3f} & {St:.2f} \\\\\n")
        name = {"FSI2_ny160": "kFsiTwo", "K17-rho5_ny128": "kRhoFive", "K17-Re200_ny128": "kReTwoHundred"}[run]
        macros[name + "YtipErr"] = f"{err(s['Ytip_over_D'], Y):+.1f}"
        macros[name + "Stp"] = f"{s['Stp']:.3f}"

# ---------------------------------------------------------------- pulsatile lock-in
def tip_series(run):
    H = np.loadtxt(os.path.join(R, run, "history.csv"), delimiter=",", skiprows=1)
    return H


Hs = tip_series("FSI2_ny128_T25")      # steady run of the same length (25 s) as the pulsatile run
Hp = tip_series("K17-lockin_ny128")
Ws = 6.0
ms = Hs[:, 0] > Hs[-1, 0] - Ws
mp = Hp[:, 0] > Hp[-1, 0] - Ws
rms_s = np.sqrt(np.mean((Hs[ms, 2] - 0.2 - (Hs[ms, 2] - 0.2).mean()) ** 2))
rms_p = np.sqrt(np.mean((Hp[mp, 2] - 0.2 - (Hp[mp, 2] - 0.2).mean()) ** 2))
max_s = np.abs(Hs[ms, 2] - 0.2).max()
max_p = np.abs(Hp[mp, 2] - 0.2).max()
sp = S("K17-lockin_ny128")["stats"]
# dominant frequencies of the pulsatile tip signal
y = Hp[mp, 2] - 0.2
y = y - y.mean()
dt = np.median(np.diff(Hp[mp, 0]))
Y = np.abs(np.fft.rfft(y * np.hanning(len(y))))
fr = np.fft.rfftfreq(len(y), dt)
pk = fr[np.argmax(Y)]
macros.update(lockRmsInc=f"{100 * (rms_p / rms_s - 1):+.1f}", lockMaxInc=f"{100 * (max_p / max_s - 1):+.1f}",
              lockPeak=f"{pk:.2f}", lockStp=f"{pk * 0.1:.3f}", lockForcing=f"{0.4 * 1.0 / 0.1:.1f}")

# ---------------------------------------------------------------- FSI1 (steady deflection) and FSI3
f1 = S("FSI1_ny128")
H1 = np.loadtxt(os.path.join(R, "FSI1_ny128", "history.csv"), delimiter=",", skiprows=1)
i10 = np.argmin(np.abs(H1[:, 0] - 10.0))
st1 = f1["stats"]
macros.update(fsiOneDragErr=f"{err(st1['drag']['mean'], 14.295):+.1f}",
              fsiOneLiftErr=f"{err(st1['lift']['mean'], 0.7638):+.1f}",
              fsiOneUyErr=f"{err(st1['uy']['mean'], 0.8209e-3):+.1f}",
              fsiOneUxErr=f"{err(st1['ux']['mean'], 0.0227e-3):+.1f}",
              fsiOneUy=f"{1e3 * st1['uy']['mean']:.3f}", fsiOneUx=f"{1e3 * st1['ux']['mean']:.4f}",
              fsiOneDrag=f"{st1['drag']['mean']:.2f}", fsiOneLift=f"{st1['lift']['mean']:.3f}",
              fsiOneDrift=f"{100 * abs(H1[-1, 2] - H1[i10, 2]) / abs(H1[-1, 2] - 0.2):.1f}")
# the same case with the previous tip-face marker spacing (0.8 dx), kept for comparison
if os.path.exists(os.path.join(R, "FSI1_ny128_tip08", "summary.json")):
    H0 = np.loadtxt(os.path.join(R, "FSI1_ny128_tip08", "history.csv"), delimiter=",", skiprows=1)
    macros.update(fsiOneOldUyFive=f"{1e3 * (H0[np.argmin(np.abs(H0[:, 0] - 5.0)), 2] - 0.2):.2f}",
                  fsiOneOldUyEnd=f"{1e3 * (H0[-1, 2] - 0.2):.2f}")
with open(os.path.join(P, "tab_fsi1.tex"), "w") as f:
    f.write(f"IBFlex2D ($780\\times128$) & {macros['fsiOneUx']} & {macros['fsiOneUy']} & "
            f"{macros['fsiOneDrag']} & {macros['fsiOneLift']} \\\\\n")
    f.write("Turek \\& Hron \\cite{TurekHron2006} & 0.0227 & 0.8209 & 14.295 & 0.7638 \\\\\n")
f3 = S("FSI3_ny128")["stats"]
macros.update(fsiThreeUyErr=f"{err(1e3 * f3['uy']['amp'], 34.38):+.1f}",
              fsiThreeFreqErr=f"{err(f3['uy']['f'], 5.3):+.1f}",
              fsiThreeDragErr=f"{err(f3['drag']['mean'], 457.3):+.1f}",
              fsiThreeLiftErr=f"{err(f3['lift']['amp'], 149.78):+.1f}",
              fsiThreeLiftFiltErr=f"{err(f3['lift_filtered']['amp'], 149.78):+.1f}")

# ---------------------------------------------------------------- Taylor-Green verification of the fluid solver
tg = json.load(open("validation/taylor_green.json"))
with open(os.path.join(P, "tab_tg.tex"), "w") as f:
    for r in tg:
        o = f"{r['order']:.2f}" if "order" in r else "--"
        mant, ex_ = f"{r['err']:.2e}".split("e")
        f.write(f"${r['ny']}^2$ & {r['dt']:.2e} & ${mant}\\times10^{{{int(ex_)}}}$ & {o} \\\\\n")
macros.update(tgOrderMin=f"{min(r['order'] for r in tg if 'order' in r):.2f}")

# ---------------------------------------------------------------- free flag (Huang et al. 2007)
FREF = dict(A=(0.35, 0.38), St=(0.30, 0.32))
flag_rows = [("FLAG-H07_ny256", "32", "$\\Delta t_0$"), ("FLAG-H07_ny384", "48", "$\\Delta t_0$"),
             ("FLAG-H07_ny512", "64", "$\\Delta t_0$"), ("FLAG-H07_ny768", "96", "$\\Delta t_0$"),
             ("FLAG-H07_ny384_dthalf", "48", "$\\Delta t_0/2$")]
with open(os.path.join(P, "tab_flag.tex"), "w") as f:
    for run, res, dtl in flag_rows:
        st = S(run)["stats"]
        f.write(f"$12\\times8$, 6 & {res} & {dtl} & {st['uy']['amp']:.3f} & {st['uy']['f']:.3f} & "
                f"{st['Cd']['time_mean']:.3f} \\\\\n")
    f.write("\\midrule\n")
    DS = os.path.join(R, "domain_study")
    for run, lab in (("FLAG-H07_ny192", "$7\\times4$, 1.5"), ("FLAG-H07_L48_Ly8", "$7\\times8$, 1.5"),
                     ("FLAG-H07_ny192_up4", "$10\\times4$, 4"), ("FLAG-H07_ny192_up8", "$14\\times4$, 8")):
        st = json.load(open(os.path.join(DS, run, "summary.json")))["stats"]
        f.write(f"{lab} & 48 & $\\Delta t_0$ & {st['uy']['amp']:.3f} & {st['uy']['f']:.3f} & "
                f"{st['Cd']['time_mean']:.3f} \\\\\n")
    f.write("\\midrule\n")
    for lab, A, St in (("Huang et al.~\\cite{Huang2007}", 0.35, 0.30), ("Wang et al. (in \\cite{GozaColonius2017})", 0.35, 0.31),
                       ("Lee et al. (in \\cite{GozaColonius2017})", 0.38, 0.31), ("Goza \\& Colonius \\cite{GozaColonius2017}", 0.38, 0.32)):
        f.write(f"\\multicolumn{{3}}{{l}}{{{lab}}} & {A:.2f} & {St:.2f} & -- \\\\\n")
fa = S("FLAG-H07_ny384")["stats"]
fm = S("FLAG-H07_ny512")["stats"]
fb = S("FLAG-H07_ny768")["stats"]
fdt = S("FLAG-H07_ny384_dthalf")["stats"]
macros.update(flagA=f"{fa['uy']['amp']:.3f}", flagSt=f"{fa['uy']['f']:.3f}", flagCd=f"{fa['Cd']['time_mean']:.3f}",
              flagAmid=f"{fm['uy']['amp']:.3f}",
              flagAfine=f"{fb['uy']['amp']:.3f}", flagStfine=f"{fb['uy']['f']:.3f}",
              flagGridChange=f"{abs(err(fb['uy']['amp'], fm['uy']['amp'])):.1f}",
              flagDtChange=f"{abs(err(fdt['uy']['amp'], fa['uy']['amp'])):.1f}",
              flagAfineErrHi=f"{err(fb['uy']['amp'], 0.38):+.0f}", flagAfineErrLo=f"{err(fb['uy']['amp'], 0.35):+.0f}",
              flagSmallA=f"{json.load(open(os.path.join(R, 'domain_study', 'FLAG-H07_ny192', 'summary.json')))['stats']['uy']['amp']:.2f}")

# ---------------------------------------------------------------- performance
perf = [("ST-2D2_ny64", "Cylinder"), ("ST-2D2_ny160", "Cylinder"), ("FSI2_ny128", "FSI2"),
        ("FSI2_ny160", "FSI2"), ("FSI2_ny128_dtquarter", "FSI2, $\\Delta t_0/4$"), ("FSI3_ny128", "FSI3"),
        ("FLAG-H07_ny384", "Flag")]
with open(os.path.join(P, "tab_perf.tex"), "w") as f:
    for run, lab in perf:
        m = S(run)["meta"]
        sub = m.get("n_sub", "--")
        mk = m.get("n_markers", "--")
        mant, ex_ = f"{m['dt']:.2e}".split("e")
        dts = f"${mant}\\times10^{{{int(ex_)}}}$"
        f.write(f"{lab} & ${m['nx']}\\times{m['config']['ny']}$ & {dts} & {m['n_steps']:,}".replace(",", "{,}") +
                f" & {sub} & {mk} & {m['wall_time_s'] / 60:.1f} & {1e3 * m['wall_time_s'] / m['n_steps']:.1f} \\\\\n")

# ---------------------------------------------------------------- cost of the plate (same grid, run alone)
tp, tn = S("TIME_FSI2_ny160_plate")["meta"], S("TIME_FSI2_ny160_noplate")["meta"]
msp, msn = 1e3 * tp["wall_time_s"] / tp["n_steps"], 1e3 * tn["wall_time_s"] / tn["n_steps"]
macros.update(timePlateMs=f"{msp:.1f}", timeNoPlateMs=f"{msn:.1f}", timePlateOverhead=f"{100 * (msp / msn - 1):.0f}",
              timeGrid=f"{tp['nx']}\\times{tp['config']['ny']}")

# ---------------------------------------------------------------- beam verification (static cantilever, tip load)
from ibflex2d import Config, Simulation
for ny, name in ((48, "A"), (96, "B"), (128, "C")):
    sim = Simulation(Config(ny=ny, plate="elastic", T_end=0.01, progress_every=0))
    L, EI, Ns = sim.cfg.L_plate, sim.EI, sim.Ns
    Pl = 1e-5 * 3 * EI / L ** 3
    X = sim.X.copy(); free = np.arange(4, 2 * Ns); load = np.zeros_like(X); load[-1, 1] = Pl
    for _ in range(3):
        r = (sim.elastic_force(X) + load).ravel()[free]; Jm = np.zeros((free.size,) * 2)
        for j, k in enumerate(free):
            Xp = X.copy().ravel(); Xp[k] += 1e-9
            Jm[:, j] = ((sim.elastic_force(Xp.reshape(X.shape)) + load).ravel()[free] - r) / 1e-9
        Xr = X.ravel(); Xr[free] += np.linalg.solve(Jm, -r); X = Xr.reshape(X.shape)
    macros["beamErr" + name] = f"{100 * abs((X[-1, 1] - sim.cfg.yc) / (Pl * L ** 3 / (3 * EI)) - 1):.1f}"
    macros["beamNs" + name] = str(Ns)

# ---------------------------------------------------------------- write macros
with open(os.path.join(P, "numbers.tex"), "w") as f:
    f.write("% generated by validation/make_tables.py -- do not edit\n")
    for k, v in macros.items():
        signed = v[:1] in "+-" and v[1:2].isdigit()
        f.write(f"\\newcommand{{\\{k}}}{{{'$' + v[0] + '$' + v[1:] if signed else v}}}\n")
        if signed:                       # unsigned twin for 'within'/'below' phrasing
            f.write(f"\\newcommand{{\\{k}Abs}}{{{v[1:]}}}\n")
    f.write("\\newcommand{\\abstractsummary}{The steady deflection of the Turek--Hron FSI1 case is reproduced within "
            f"{max(abs(float(macros['fsiOneUyErr'])), 0.1):.1f}\\,\\%. For FSI2 the plate oscillation frequency is "
            f"reproduced within {max(abs(float(macros['fsiFreqErr'])), abs(float(macros['fsiFreqErrQ']))):.0f}\\,\\%, "
            "and the lock-in response to pulsatile inflow reported in the literature is recovered; the tip displacement "
            f"amplitude is underpredicted by {abs(float(macros['fsiUyAmpErr'])):.0f}\\,\\% at the default time step and by "
            f"about {abs(float(macros['fsiUyAmpErrEx'])):.0f}\\,\\% when extrapolated to zero time step. For a free flag "
            "in a uniform stream the flapping frequency lies within the spread of published results and the amplitude within a few percent of it.}\n")
open("validation/summary_table.md", "w").write("\n".join(md) + "\n")
print(json.dumps(macros, indent=1))
