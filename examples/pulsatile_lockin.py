"""Example 2: pulsatile inflow u = u_steady (1 + K sin(2 pi St_f t U/D)) (Kundu et al. 2017).
Compares the tip response for steady inflow and for K = 0.4 at St_f = 0.4 (lock-in, St_f ~ 2 Stp).

    python examples/pulsatile_lockin.py [ny]
"""
import sys
from ibflex2d import Config, Simulation, CASES, summarize

ny = int(sys.argv[1]) if len(sys.argv) > 1 else 128
out = {}
for name in ("FSI2", "K17-lockin"):
    p = dict(CASES[name]); p.update(ny=ny, T_end=25.0)
    sim = Simulation(Config(**p)); sim.run()
    s = summarize(sim, window=6.0)
    out[name] = s
    print(f"{name:11s}  Ytip/D = {s['Ytip_over_D']:.3f}   rms(u_y)/D = {s['uy']['rms'] / 0.1:.3f}   Stp = {s['Stp']:.3f}")
inc = 100 * (out["K17-lockin"]["uy"]["rms"] / out["FSI2"]["uy"]["rms"] - 1)
print(f"increase of rms tip displacement at lock-in: {inc:+.1f} %  (Kundu et al. 2017: about +16 %)")
