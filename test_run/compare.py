"""Compare the statistics of a new run with a reference summary.

    python test_run/compare.py NEW/summary.json REFERENCE/summary.json [--rtol 1e-3]

On the platform that produced the reference, results agree to round-off. Other NumPy/SciPy/FFT
builds change the last digits, and over tens of thousands of time steps these differences grow,
so the default tolerance is 1e-3 relative (0.1 %), far below the accuracy discussed in the paper.
"""
import argparse
import json
import sys

ap = argparse.ArgumentParser()
ap.add_argument("new")
ap.add_argument("reference")
ap.add_argument("--rtol", type=float, default=1e-3, help="relative tolerance (default 1e-3)")
a = ap.parse_args()

new, ref = (json.load(open(f)) for f in (a.new, a.reference))
if new.get("status") != "ok":
    print(f"FAIL: run status is {new.get('status')!r}")
    sys.exit(1)
bad, missing, worst = [], [], (0.0, "")


def walk(x, y, path="", scale=0.0):
    global worst
    if isinstance(y, dict):
        # a mean close to zero (e.g. mean lift) is compared relative to the oscillation amplitude
        sc = abs(y["amp"]) if isinstance(y.get("amp"), (int, float)) else 0.0
        for k in y:
            if k not in x:
                missing.append(f"{path}.{k}")
            else:
                walk(x[k], y[k], f"{path}.{k}", sc)
    elif isinstance(y, (int, float)) and not isinstance(y, bool):
        if not isinstance(x, (int, float)):
            bad.append((path, x, y, float("inf")))
            return
        rel = abs(x - y) / max(1e-12, abs(y), scale)
        if rel > worst[0]:
            worst = (rel, path)
        if rel > a.rtol:
            bad.append((path, x, y, rel))


walk(new["stats"], ref["stats"])
ok = not bad and not missing
print("PASS" if ok else "FAIL", f"(rtol {a.rtol:g}; largest relative difference {worst[0]:.2e} at {worst[1] or '-'})")
for p in missing:
    print(f"  missing in new run: {p}")
for p, x, y, r in bad:
    print(f"  {p}: {x} vs reference {y} (rel. diff {r:.2e})")
sys.exit(0 if ok else 1)
