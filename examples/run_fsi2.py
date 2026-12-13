"""Example 1: Turek-Hron FSI2 through the Python API (about 10-15 min on one core at ny=128).

    python examples/run_fsi2.py            # ny = 128
    python examples/run_fsi2.py 96         # quicker, coarser
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ibflex2d import Config, Simulation, CASES, summarize

ny = int(sys.argv[1]) if len(sys.argv) > 1 else 128
cfg = Config(**CASES["FSI2"], ny=ny)
sim = Simulation(cfg)
H = sim.run()
s = summarize(sim, window=3.0)
print(f"tip u_y = {1e3 * s['uy']['mean']:.2f} +- {1e3 * s['uy']['amp']:.2f} mm at {s['uy']['f']:.2f} Hz "
      f"(Turek & Hron: 1.23 +- 80.6 mm at 2.0 Hz)")

fig, ax = plt.subplots(2, 1, figsize=(8, 5), sharex=True)
ax[0].plot(H[:, 0], 1e3 * (H[:, 2] - cfg.yc)); ax[0].set_ylabel("tip $u_y$ [mm]")
ax[1].plot(H[:, 0], cfg.rho_f_SI * H[:, 4]); ax[1].set_ylabel("lift [N/m]"); ax[1].set_xlabel("t [s]")
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("fsi2_history.png", dpi=150)
print("saved fsi2_history.png")
