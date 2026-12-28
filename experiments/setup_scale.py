"""Share of savings kept by a pair vs setup-cost scale kappa and leaving cost delta (gamma = 0).

Setup times are set to zero (tau = 0, K rescaled as K * mu / (mu + tau)). For each setting,
seed, pair in PAIRS and kappa in KAPPAS: solve IR; if S_IR < 1e-4 * sumV the cell is recorded
and skipped, otherwise solve STAY with gamma = 0 for each delta in DELTAS.

Usage:
  python experiments/setup_scale.py --setting base --seeds 0-9 --jobs 4 [--time-limit 20] [--out DIR]
  python experiments/setup_scale.py --report [--out DIR]

Output: <out>/<setting>_seed_XXX.json, one per (setting, seed), written atomically after each
cell. Cells already present are skipped on rerun. Default out: results/setup_scale.
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ally.stay import Prepared, StayConfig, StayInstance, generate_stay, solve_pair  # noqa: E402

SETTINGS = {"base": dict(co=15.0, bT=50.0), "tight": dict(co=200.0, bT=500.0)}
KAPPAS = (0.0, 0.02, 0.1, 0.25, 1.0, 4.0, 16.0)
DELTAS = (0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3)
PAIRS = [(0, 1), (2, 3), (4, 5)]
COMMON_KAPPAS = (0.02, 0.25, 1.0, 4.0, 16.0)
SHARE_MIN = 0.005      # a cell counts when S_IR >= 0.5% of sumV
SKIP_MIN = 1e-4        # cells with S_IR below this share of sumV are not solved for STAY
GAP_TOL = 0.05         # solves with S_ub - S_inc > 0.05 S_IR are counted as open
NONE_D = 9.0           # printed value for "no delta in the grid"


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
    keys = ("S_inc", "S_ub", "status", "gap", "time", "nodes", "abs_gap", "polished",
            "warm_feasible", "n_binary")
    return {k: r[k] for k in keys}


def setup_free_instance(setting: str, seed: int, kappa: float) -> StayInstance:
    """Same random numbers for every kappa; setup times zero, K rescaled to match."""
    cfg = StayConfig(name=setting, kappa=kappa, **SETTINGS[setting])
    inst = generate_stay(cfg, seed)
    K = inst.K * inst.mu / (inst.mu + inst.tau)
    return StayInstance(cfg, seed, inst.mu, np.zeros(inst.N), K, inst.f, inst.d)


def run_seed(setting: str, seed: int, out_dir: str, time_limit: float):
    path = Path(out_dir) / f"{setting}_seed_{seed:03d}.json"
    if path.exists():
        data = json.loads(path.read_text())
    else:
        data = dict(setting=setting, seed=seed, time_limit=time_limit, cells=[])
    done = {(c["i"], c["j"], c["kappa"]) for c in data["cells"]}
    t_seed = time.perf_counter()
    for kappa in KAPPAS:
        todo = [(i, j) for i, j in PAIRS if (i, j, kappa) not in done]
        if not todo:
            continue
        inst = setup_free_instance(setting, seed, kappa)
        prep = Prepared(inst)
        V0 = [prep.alone(p)[0] for p in range(inst.N)]
        for i, j in todo:
            sumV = V0[i] + V0[j]
            ir = solve_pair(inst, i, j, "ir", time_limit=time_limit, prep=prep)
            S_ir = ir["S_inc"] or 0.0
            cell = dict(i=i, j=j, kappa=kappa, V0s=V0, sumV=sumV, S_IR=S_ir,
                        share_IR=S_ir / sumV, ir=_summary(ir), skipped=False, stay={})
            if S_ir < SKIP_MIN * sumV:
                cell["skipped"] = True
            else:
                abs_gap = max(0.01 * S_ir, 1e-6 * sumV)
                for dl in DELTAS:
                    r = solve_pair(inst, i, j, "stay", gamma=0.0, delta=dl, abs_gap=abs_gap,
                                   time_limit=time_limit, prep=prep)
                    cell["stay"][str(dl)] = _summary(r)
            data["cells"].append(cell)
            done.add((i, j, kappa))
            data["elapsed_s"] = time.perf_counter() - t_seed
            _write_atomic(path, data)
    data["done"] = True
    data["elapsed_s"] = time.perf_counter() - t_seed
    _write_atomic(path, data)
    return str(path), "ok"


# ----------------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------------
def _load_cells(out_dir):
    cells = []
    for path in sorted(Path(out_dir).glob("*_seed_*.json")):
        data = json.loads(path.read_text())
        for c in data["cells"]:
            c["setting"] = data["setting"]
            c["seed"] = data["seed"]
            cells.append(c)
    return cells


def _counted(c):
    return c["sumV"] > 0 and c["S_IR"] / c["sumV"] >= SHARE_MIN


def _shares(c):
    """Kept share S_inc / S_IR for each delta in DELTAS (nan if no incumbent)."""
    out = []
    for dl in DELTAS:
        r = c["stay"].get(str(dl))
        if r is None or r["S_inc"] is None or c["S_IR"] <= 0:
            out.append(np.nan)
        else:
            out.append(r["S_inc"] / c["S_IR"])
    return out


def _d_thresh(share, thr):
    for dl, s in zip(DELTAS, share):
        if s >= thr:
            return dl
    return np.inf


def _fmt_d(vals):
    a = np.array([NONE_D if np.isinf(v) else v for v in vals], float)
    if a.size == 0:
        return "n/a"
    q1, q2, q3 = np.percentile(a, [25, 50, 75])
    return f"{q2:g} [{q1:g}, {q3:g}]"


def _d_table(cells, label):
    lines = [f"  {label}  (n = {len(cells)} cells)"]
    if not cells:
        return lines
    shares = [_shares(c) for c in cells]
    med = []
    for k, dl in enumerate(DELTAS):
        col = [s[k] for s in shares if not np.isnan(s[k])]
        med.append(f"{np.median(col):.3f}" if col else "n/a")
    lines.append("    median kept share by delta: " + "  ".join(
        f"{dl:g}:{m}" for dl, m in zip(DELTAS, med)))
    lines.append("    d50 median [q1, q3]: " + _fmt_d(
        [_d_thresh(s, 0.5) for s in shares]))
    lines.append("    d10 median [q1, q3]: " + _fmt_d(
        [_d_thresh(s, 0.1) for s in shares]))
    return lines


def report(out_dir):
    cells = _load_cells(out_dir)
    lines = []
    if not cells:
        lines.append(f"no results in {out_dir}")
    settings = sorted({c["setting"] for c in cells}, key=lambda s: list(SETTINGS).index(s))
    for setting in settings:
        lines.append(f"== setting {setting} ==")
        sc = [c for c in cells if c["setting"] == setting]
        for kappa in KAPPAS:
            cs = [c for c in sc if c["kappa"] == kappa]
            cnt = [c for c in cs if _counted(c)]
            rel = [c["S_IR"] / c["sumV"] for c in cs if c["sumV"] > 0]
            times = [c["ir"]["time"] for c in cs]
            bad = n_stay = 0
            for c in cnt:
                for r in c["stay"].values():
                    if r["S_inc"] is None or r["S_ub"] is None:
                        continue
                    n_stay += 1
                    if r["S_ub"] - r["S_inc"] > GAP_TOL * c["S_IR"]:
                        bad += 1
                times += [r["time"] for r in c["stay"].values()]
            lines.append(f"kappa {kappa:g}: cells {len(cs)}, counted (S_IR>=0.5% sumV) {len(cnt)}, "
                         f"median S_IR/sumV over all cells "
                         f"{(np.median(rel) if rel else float('nan')):.4f}")
            lines += _d_table(cnt, "counted cells")
            lines.append(f"    open solves (S_ub - S_inc > 0.05 S_IR): {bad} of {n_stay}")
            if times:
                lines.append(f"    solve time s: median {np.median(times):.2f}, "
                             f"max {np.max(times):.2f}, n {len(times)}")
        # pairs counted at every kappa in COMMON_KAPPAS
        by_key = {}
        for c in sc:
            by_key.setdefault((c["seed"], c["i"], c["j"]), {})[c["kappa"]] = c
        common = []
        for key, per in by_key.items():
            if all(k in per and _counted(per[k]) for k in COMMON_KAPPAS):
                common.append(per)
        lines.append(f"-- pairs counted at every kappa in {{{', '.join(f'{k:g}' for k in COMMON_KAPPAS)}}}: "
                     f"{len(common)} pairs")
        for kappa in COMMON_KAPPAS:
            lines += _d_table([per[kappa] for per in common], f"kappa {kappa:g}, common pairs")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "report.txt").write_text(text)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--setting", choices=sorted(SETTINGS))
    ap.add_argument("--seeds", help="a-b, inclusive")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--time-limit", type=float, default=20.0)
    ap.add_argument("--out", default=str(ROOT / "results" / "setup_scale"))
    ap.add_argument("--report", action="store_true")
    args = ap.parse_args(argv)
    if args.report:
        report(args.out)
        return
    if not args.setting or not args.seeds:
        ap.error("--setting and --seeds are required unless --report is given")
    seeds = _parse_seeds(args.seeds)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futs = [pool.submit(run_seed, args.setting, s, args.out, args.time_limit) for s in seeds]
        for fu in futs:
            path, status = fu.result()
            print(status, path, flush=True)


if __name__ == "__main__":
    main()
