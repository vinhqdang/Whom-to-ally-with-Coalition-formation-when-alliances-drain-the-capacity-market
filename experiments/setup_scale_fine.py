"""Finer follow-up to setup_scale.py, decided after its results were seen (exploratory).

The eight pairs that count at every kappa from 0.02. Leaving cost as an amount: x times the sum of stand-alone costs at
kappa = 0, the same amount at every kappa, split between the plants in proportion to their stand-alone cost. Longer time limit.
Run: python experiments/setup_scale_fine.py --jobs 4      Table: --report
"""
import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys  # noqa: E402

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ally.stay import Prepared, StayConfig, StayInstance, generate_stay, solve_pair  # noqa: E402

SET = {"base": dict(co=15.0, bT=50.0), "tight": dict(co=200.0, bT=500.0)}
PAIRS = [("base", 301, 0), ("base", 301, 4), ("base", 303, 4), ("tight", 300, 0), ("tight", 300, 2),
         ("tight", 301, 0), ("tight", 301, 4), ("tight", 303, 4)]
KAPPAS = (0.02, 1.0, 4.0, 16.0)
XS = (0.002, 0.005, 0.01, 0.015, 0.02, 0.03, 0.045)
OUT = ROOT / "results" / "setup_scale" / "fine.json"


def prepare(setting, seed, kappa):
    cfg = StayConfig(name="fine", kappa=kappa, **SET[setting])
    q = generate_stay(cfg, seed)
    return StayInstance(cfg, seed, q.mu, np.zeros(q.N), q.K * q.mu / (q.mu + q.tau), q.f, q.d)


def job(a):
    setting, seed, i, kappa, x, limit = a
    q0 = Prepared(prepare(setting, seed, 0.0))
    ref = q0.alone(i)[0] + q0.alone(i + 1)[0]
    inst = prepare(setting, seed, kappa)
    prep = Prepared(inst)
    tot = prep.alone(i)[0] + prep.alone(i + 1)[0]
    s = solve_pair(inst, i, i + 1, "ir", prep=prep, time_limit=60)["S_inc"]
    r = solve_pair(inst, i, i + 1, "stay", gamma=0.0, delta=x * ref / tot, abs_gap=0.02 * s, time_limit=limit, prep=prep)
    return dict(setting=setting, seed=seed, i=i, kappa=kappa, x=x, S_IR=s, lo=r["S_inc"] / s, hi=r["S_ub"] / s, time=r["time"])


def report(rows):
    for k in KAPPAS:
        print(f"kappa {k}: median kept share, lower and upper bound, by amount x")
        for key in ("lo", "hi"):
            print("  ", key, " ".join(f"{np.median([r[key] for r in rows if r['kappa'] == k and r['x'] == x]):.2f}" for x in XS))
    print("least x keeping half, range from the bounds")
    for p in PAIRS:
        out = []
        for k in KAPPAS:
            R = sorted((r for r in rows if (r["setting"], r["seed"], r["i"], r["kappa"]) == p + (k,)), key=lambda r: r["x"])
            f = lambda key: next((r["x"] for r in R if r[key] >= 0.5), 9)
            out.append(f"{f('hi')}..{f('lo')}")
        print("  ", p, " | ".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--time-limit", type=float, default=120)
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    rows = json.loads(OUT.read_text()) if OUT.exists() else []
    if not a.report:
        done = {(r["setting"], r["seed"], r["i"], r["kappa"], r["x"]) for r in rows}
        todo = [p + (k, x, a.time_limit) for k in KAPPAS for p in PAIRS for x in XS if p + (k, x) not in done]
        with ProcessPoolExecutor(a.jobs) as pool:
            for fu in as_completed([pool.submit(job, t) for t in todo]):
                rows.append(fu.result())
                OUT.with_suffix(".tmp").write_text(json.dumps(rows, indent=0))
                os.replace(OUT.with_suffix(".tmp"), OUT)
    report(rows)
