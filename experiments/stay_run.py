"""Stay-or-leave pair runs (experiments/protocol_v3.md, sections 2-5).

For each seed and each pair in PAIRS (0-based plants: (0,1), (2,3), (4,5)):
  IR (full commitment), and for each gamma in the config's grid and each arm in the config's
  arm list: incumbent and bound, status, time, exact violation, breakage, lot size, hour debt.
  Delta variants (STAY only, where the config lists them) are stored under "delta" keys.

Per config (protocol section 5, Runs):
  stay_k025, stay_k1, stay_k4: all arms; stay_k025 and stay_k4 also STAY with delta 0 and 0.01.
  stay_k05, stay_k2: IR and STAY.

Usage:
  python experiments/stay_run.py --config stay_k1 --seeds 0-1 --jobs 2 [--decision]
--decision is required for seeds >= 200 (decision run); it is never used for the pilot.
Output: results/raw/<config>/seed_XXX.json. Writes are atomic; a checkpoint is written after
each pair; a seed whose file is marked done is skipped on rerun. Time limit 120 s per solve.
"""
import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ally.stay import (DELTA, STAY, Prepared, breakage, generate_stay,  # noqa: E402
                       plan_stats, solve_pair, violation)

PAIRS = [(0, 1), (2, 3), (4, 5)]
ALL_ARMS = ("stay", "cap", "avg", "fair")
RUNS = {
    "stay_k025": dict(arms=ALL_ARMS, delta_variants=(0.0, 0.01)),
    "stay_k05": dict(arms=("stay",), delta_variants=()),
    "stay_k1": dict(arms=ALL_ARMS, delta_variants=()),
    "stay_k2": dict(arms=("stay",), delta_variants=()),
    "stay_k4": dict(arms=ALL_ARMS, delta_variants=(0.0, 0.01)),
}
TIME_LIMIT = 120.0


def _parse_seeds(text):
    a, b = text.split("-")
    return list(range(int(a), int(b) + 1))


def _write_atomic(path: Path, data: dict):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w") as fh:
        json.dump(data, fh, indent=1)
    os.replace(tmp, path)


def _summary(r):
    keys = ("S_inc", "S_ub", "status", "gap", "time", "nodes", "n_binary", "warm_feasible",
            "polished", "abs_gap", "delta")
    return {k: r[k] for k in keys}


def _cell(inst, prep, i, j, arm, g, delta, abs_gap, S_ir, sumV):
    r = solve_pair(inst, i, j, arm, gamma=g, delta=delta, abs_gap=abs_gap,
                   time_limit=TIME_LIMIT, prep=prep)
    entry = _summary(r)
    if r["plans"] is not None:
        rule = "cap" if arm == "cap" else "stay"
        entry["violation"] = violation(inst, i, j, r["plans"], g, delta, prep, rule=rule)
        entry["breakage"] = breakage(inst, i, j, r["plans"], g, delta, prep)
        entry.update(plan_stats(inst, i, j, r["plans"]))
    return entry


def run_seed(config: str, seed: int, out_dir: str):
    out = Path(out_dir) / config / f"seed_{seed:03d}.json"
    if out.exists():
        prev = json.loads(out.read_text())
        if prev.get("done"):
            return str(out), "skipped"
        data = prev
    else:
        data = dict(config=config, seed=seed, kappa=STAY[config].kappa, done=False, pairs=[])
    cfg = STAY[config]
    run = RUNS[config]
    inst = generate_stay(cfg, seed)
    prep = Prepared(inst)
    V0 = [prep.alone(p)[0] for p in range(inst.N)]
    data["V0"] = V0
    done = {(p["i"], p["j"]) for p in data["pairs"]}
    t_seed = time.perf_counter()
    for i, j in PAIRS:
        if (i, j) in done:
            continue
        sumV = V0[i] + V0[j]
        ir = solve_pair(inst, i, j, "ir", time_limit=TIME_LIMIT, prep=prep)
        S_ir = ir["S_inc"] or 0.0
        abs_gap = max(0.005 * S_ir, 1e-6 * sumV)
        rec = dict(i=i, j=j, V_i0=V0[i], V_j0=V0[j], sumV=sumV, ir=_summary(ir),
                   S_IR_over_sumV=S_ir / sumV, arms={}, delta={})
        for g in cfg.gammas:
            key = str(g)
            rec["arms"][key] = {}
            for arm in run["arms"]:
                rec["arms"][key][arm] = _cell(inst, prep, i, j, arm, g, DELTA, abs_gap, S_ir, sumV)
        for dl in run["delta_variants"]:
            dkey = str(dl)
            rec["delta"][dkey] = {}
            for g in cfg.gammas:
                rec["delta"][dkey][str(g)] = {
                    "stay": _cell(inst, prep, i, j, "stay", g, dl, abs_gap, S_ir, sumV)}
        data["pairs"].append(rec)
        done.add((i, j))
        data["elapsed_s"] = time.perf_counter() - t_seed
        _write_atomic(out, data)
    data["done"] = True
    data["elapsed_s"] = time.perf_counter() - t_seed
    _write_atomic(out, data)
    return str(out), "ok"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True, choices=sorted(STAY))
    ap.add_argument("--seeds", required=True, help="a-b, inclusive")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--decision", action="store_true",
                    help="required for seeds >= 200 (decision run); not used for the pilot")
    ap.add_argument("--out", default=str(ROOT / "results" / "raw"))
    args = ap.parse_args(argv)
    seeds = _parse_seeds(args.seeds)
    if any(s >= 200 for s in seeds) and not args.decision:
        raise SystemExit("seeds >= 200 need --decision")
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futs = [pool.submit(run_seed, args.config, s, args.out) for s in seeds]
        for fu in futs:
            path, status = fu.result()
            print(status, path, flush=True)


if __name__ == "__main__":
    main()
