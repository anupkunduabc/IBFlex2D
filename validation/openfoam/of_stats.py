"""Extract Cd_max, Cl_max, St, delta-p from an OpenFOAM Schafer-Turek 2D-2 run (last `win` seconds)."""
import sys, json, numpy as np


def stats(case, win=1.0, tmax=5.5):
    d = np.loadtxt(f"{case}/postProcessing/forceCoeffs/0/forceCoeffs.dat", comments="#")
    t, cd, cl = d[:, 0], d[:, 2], d[:, 3]
    m = (t > tmax - win) & (t <= tmax)
    z = cl[m] - cl[m].mean(); tt = t[m]
    zc = tt[1:][(z[:-1] < 0) & (z[1:] >= 0)]
    St = 0.1 / np.mean(np.diff(zc))
    pr = np.loadtxt(f"{case}/postProcessing/probes/0/p", comments="#")
    dp = pr[:, 1] - pr[:, 2]
    mp = (pr[:, 0] > tmax - win) & (pr[:, 0] <= tmax)
    ncell = int(open(f"{case}/log.checkMesh").read().split("cells:")[1].split()[0])
    return dict(case=case, cells=ncell, Cd_max=float(cd[m].max()), Cd_mean=float(cd[m].mean()),
                Cl_max=float(cl[m].max()), St=float(St), dp_max=float(dp[mp].max()),
                window=(tmax - win, tmax))


if __name__ == "__main__":
    for c in sys.argv[1:]:
        r = stats(c)
        print(json.dumps(r))
        json.dump(r, open(f"result_{c}.json", "w"), indent=1)
