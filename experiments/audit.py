"""Re-solve a random sample of stored coalition values with HiGHS.

Usage: python experiments/audit.py --config base --per-seed 12 --jobs 4
Writes results/audit_<config>.json.
"""
import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ally.instance import CONFIGS, generate  # noqa: E402
from ally.milp import CoalitionModel  # noqa: E402


def one(job):
    config, seed, rec = job
    b = CoalitionModel(generate(CONFIGS[config], seed), rec["S"]).solve(rec["delta"])
    ok = rec["value"] >= b["bound"] - 1e-3 and rec["bound"] <= b["value"] + 1e-3
    return dict(seed=seed, S=rec["S"], delta=rec["delta"], stored=rec["value"], highs=b["value"],
                highs_optimal=b["optimal"], consistent=bool(ok))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="base")
    ap.add_argument("--per-seed", type=int, default=12)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    jobs = []
    for p in sorted((ROOT / "results" / "raw" / f"{a.config}_cap4").glob("seed_???.json")):
        raw = json.loads(p.read_text())
        pick = np.random.default_rng(raw["seed"]).choice(len(raw["solves"]), a.per_seed, replace=False)
        jobs += [(a.config, raw["seed"], raw["solves"][i]) for i in pick]
    with ProcessPoolExecutor(a.jobs) as ex:
        res = list(ex.map(one, jobs))
    rel = [abs(r["stored"] - r["highs"]) / abs(r["highs"]) for r in res]
    out = dict(n=len(res), n_inconsistent=sum(not r["consistent"] for r in res),
               n_highs_not_optimal=sum(not r["highs_optimal"] for r in res),
               max_rel_difference=max(rel), records=res)
    (ROOT / "results" / f"audit_{a.config}.json").write_text(json.dumps(out))
    print({k: v for k, v in out.items() if k != "records"})
