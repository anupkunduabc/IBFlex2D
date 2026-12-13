"""Order-of-accuracy check of the fluid solver (no immersed boundary).

Decaying Taylor-Green vortex in a closed unit box with free-slip walls:
    u =  U sin(pi x) cos(pi y) exp(-2 pi^2 nu t),
    v = -U cos(pi x) sin(pi y) exp(-2 pi^2 nu t).
This field has zero normal velocity and zero shear stress on all four walls, so it is an
exact solution of the discrete problem's boundary conditions (Config(domain="box")).
The convective term is balanced by the pressure gradient, so the test exercises the
convective and viscous discretisation, the AB2 time integration and the DCT projection.

    python validation/verify_taylor_green.py            # prints the table, writes JSON
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from ibflex2d import Config, Simulation  # noqa: E402


def taylor_green_error(ny, nu=0.01, U=1.0, T=0.2, cfl=0.3):
    """max-norm velocity error at t = T on an ny x ny grid."""
    cfg = Config(domain="box", body="none", plate="none", Lx=1.0, Ly=1.0, ny=ny,
                 U_mean=U, nu=nu, cfl=cfl, T_end=T, ramp_time=0.0, progress_every=0, sample_every=10 ** 9)
    sim = Simulation(cfg)
    k = np.pi
    sim.u = U * np.sin(k * sim.xu)[:, None] * np.cos(k * sim.yu)[None, :]
    sim.v = -U * np.cos(k * sim.xv)[:, None] * np.sin(k * sim.yv)[None, :]
    sim.run(log=None)
    t = sim.n_steps * sim.dt
    g = np.exp(-2 * k ** 2 * nu * t)
    ue = U * np.sin(k * sim.xu)[:, None] * np.cos(k * sim.yu)[None, :] * g
    ve = -U * np.cos(k * sim.xv)[:, None] * np.sin(k * sim.yv)[None, :] * g
    err = max(np.abs(sim.u - ue)[:, 1:-1].max(), np.abs(sim.v - ve)[1:-1, :].max())
    return float(err), sim.dt


def main(grids=(16, 32, 64, 128)):
    rows = []
    for n in grids:
        e, dt = taylor_green_error(n)
        rows.append(dict(ny=n, dt=dt, err=e))
    for a, b in zip(rows[:-1], rows[1:]):
        b["order"] = float(np.log(a["err"] / b["err"]) / np.log(b["ny"] / a["ny"]))
    print(f"{'grid':>8s} {'dt':>10s} {'max error':>12s} {'order':>6s}")
    for r in rows:
        print(f"{r['ny']:>4d}^2   {r['dt']:10.3e} {r['err']:12.4e} {r.get('order', float('nan')):6.2f}")
    out = os.path.join(os.path.dirname(__file__), "taylor_green.json")
    json.dump(rows, open(out, "w"), indent=1)
    return rows


if __name__ == "__main__":
    main()
