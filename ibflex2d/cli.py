"""Command-line interface.

    python -m ibflex2d run FSI2 --ny 128 --out results/fsi2
    python -m ibflex2d run FSI2 --set K=0.4 --set St_f=0.4 --set T_end=25
    python -m ibflex2d list
"""
import argparse
import dataclasses
import json
import os
import sys

import numpy as np

from .cases import CASES
from .post import summarize
from .solver import Config, Simulation, HISTORY_COLUMNS, DivergenceError


def _coerce(field, text):
    typ = {f.name: f.type for f in dataclasses.fields(Config)}[field]
    typ = typ if isinstance(typ, str) else typ.__name__
    if typ == "bool":
        return text.lower() in ("1", "true", "yes")
    if typ == "int":
        return int(text)
    if typ == "float":
        return float(text)
    return text


def build_config(case, ny=None, overrides=()):
    params = dict(CASES[case]) if case else {}
    if ny:
        params["ny"] = ny
    for item in overrides:
        k, v = item.split("=", 1)
        params[k] = _coerce(k, v)
    return Config(**params)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="ibflex2d", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list", help="list predefined cases")
    r = sub.add_parser("run", help="run a case")
    r.add_argument("case", choices=sorted(CASES))
    r.add_argument("--ny", type=int, default=None, help="cells across the channel (default 128)")
    r.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                   help="override any Config field, e.g. --set cfl=0.15")
    r.add_argument("--window", type=float, default=3.0, help="statistics window at the end [s]")
    r.add_argument("--filter", type=float, default=None, help="also report low-pass filtered forces [Hz]")
    r.add_argument("--out", default=None, help="output directory (default results/<case>_ny<ny>)")
    a = ap.parse_args(argv)

    if a.cmd == "list":
        for k, v in CASES.items():
            print(f"{k:12s} {v}")
        return 0

    cfg = build_config(a.case, a.ny, a.set)
    out = a.out or os.path.join("results", f"{a.case}_ny{cfg.ny}")
    os.makedirs(out, exist_ok=True)
    sim = Simulation(cfg)
    try:
        sim.run()
    except DivergenceError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        json.dump(dict(case=a.case, status="diverged", message=str(e), meta=sim.metadata()),
                  open(os.path.join(out, "summary.json"), "w"), indent=1)
        return 2
    res = dict(case=a.case, status="ok", meta=sim.metadata(), stats=summarize(sim, a.window, a.filter))
    json.dump(res, open(os.path.join(out, "summary.json"), "w"), indent=1)
    np.savetxt(os.path.join(out, "history.csv"), sim.history, delimiter=",",
               header=",".join(HISTORY_COLUMNS), comments="")
    if cfg.field_dt > 0:
        t, f, plates = sim.fields
        np.savez_compressed(os.path.join(out, "fields.npz"), t=t, uv=np.array(f), p=np.array(sim.pressure_fields),
                            plate=np.array(plates) if sim.has_plate else np.zeros(0),
                            solid=sim.solid_p, meta=json.dumps(sim.metadata()))
    print(json.dumps(res["stats"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
