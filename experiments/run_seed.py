"""Run one seed of one config: singles, partitions on the grid, control.

Usage: python experiments/run_seed.py --config base --seed 0 [--cap 4]
Writes results/raw/<config>_cap<cap>/seed_XXX.json. Checkpoints after each
stage to seed_XXX.partial.json and resumes from it. Exits at once if the
final file exists.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ally.instance import CONFIGS, Config, generate  # noqa: E402
from ally.oracle import Oracle  # noqa: E402
from ally.partition import coalitions, partition_record  # noqa: E402

SPLIT = 2  # kappa indices below this are run last
TIMING_KEYS = ("wall_time_s",)


class StopRun(Exception):
    """Raised by tests to simulate an interruption after a checkpoint."""


def _atomic_write(path: Path, obj) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w") as fh:
        json.dump(obj, fh, sort_keys=True)
    os.replace(tmp, path)


def bisect_order(grid: list) -> list:
    """End points first, then midpoints, so that concavity chords are short."""
    order, queue = [0, len(grid) - 1], [(0, len(grid) - 1)]
    while queue:
        a, b = queue.pop(0)
        if b - a > 1:
            m = (a + b) // 2
            order.append(m)
            queue += [(a, m), (m, b)]
    return [grid[i] for i in dict.fromkeys(order)]


def run(cfg: Config, seed: int, cap: int, out_dir: Path, stop_after: int | None = None,
        singles_only: bool = False, large_kappa_only: bool = False) -> Path:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    final = out_dir / f"seed_{seed:03d}.json"
    partial = out_dir / f"seed_{seed:03d}.partial.json"
    if final.exists():
        return final

    t_start = time.perf_counter()
    inst = generate(cfg, seed)
    orc = Oracle(inst, cap=cap)
    grid = list(cfg.grid)
    all_coal = coalitions(inst.N, cap)

    state = dict(stage="init", done=0, records=[], wall_prev=0.0)
    if partial.exists():
        with open(partial) as fh:
            saved = json.load(fh)
        if saved["config"] != json.loads(json.dumps(cfg.to_dict())):
            raise RuntimeError(f"{partial} was written with another config")
        orc.load_state(saved["oracle"])
        state = saved["state"]
    elif cfg.name == "fine":
        # Same instances as an earlier run: start from its solved values.
        prior = "base_cap4" if cap == 4 else f"fine_cap{cap - 1}"
        base = json.loads((out_dir.parent / prior / final.name).read_text())
        for r in base["solves"]:
            r = dict(r, C=r["value"] - r["delta"] * r["Q"],
                     gap=(r["value"] - r["bound"]) / abs(r["value"]))
            orc.exact[(tuple(r["S"]), r["delta"])] = r
            orc.solved_at[tuple(r["S"])].add(r["delta"])
    t_prev = state.get("wall_prev", 0.0)

    def checkpoint():
        state["wall_prev"] = t_prev + time.perf_counter() - t_start
        _atomic_write(partial, dict(config=cfg.to_dict(), oracle=orc.dump_state(), state=state))

    # Stage A: singles on the grid, and the exact envelope for the control.
    if state["stage"] == "init":
        for i in range(inst.N):
            for d in grid:
                orc.solve((i,), d)
            orc.solve((i,), 0.0)
            orc.single_envelope_lines(i)
        state["stage"] = "singles"
        checkpoint()
    if singles_only:
        return partial

    V0 = np.array([orc.value((i,), 0.0) for i in range(inst.N)])
    Vmax = np.array([orc.value((i,), cfg.dmax) for i in range(inst.N)])
    u_dmax = Vmax - V0
    kappa_base = float(u_dmax.mean())
    kappas = [float(k * kappa_base) for k in cfg.kappa_factors]
    Q_solo_c0 = float(sum(orc.solve((i,), cfg.c0)["Q"] for i in range(inst.N)))
    phi_scale = (cfg.dmax - cfg.c0) * Q_solo_c0

    # Stage B: partitions on the grid, one delta at a time, all kappas.
    # Large kappas first (few coalitions matter), then the expensive small ones.
    # The order only affects run time.
    groups = [range(len(kappas) - 1, SPLIT - 1, -1), range(min(SPLIT, len(kappas)) - 1, -1, -1)]
    tasks = [(d, g) for g in groups for d in bisect_order(grid) if len(g)]
    while state["done"] < len(tasks):
        d, group = tasks[state["done"]]
        if large_kappa_only and group is groups[1]:
            return partial
        for ki in group:
            kap = kappas[ki]
            rec = partition_record(orc, d, kap, cap=cap, all_coal=all_coal)
            rec["kappa_index"] = ki
            state["records"].append(rec)
        state["done"] += 1
        checkpoint()
        if stop_after is not None and state["done"] >= stop_after:
            raise StopRun(f"stopped after delta index {state['done'] - 1}")

    # Control: single plants only, 200 equally spaced points on [c0, dmax].
    ctrl_d = np.linspace(cfg.c0, cfg.dmax, cfg.n_ctrl)
    ctrl_V = np.zeros(cfg.n_ctrl)
    ctrl_Q = np.zeros(cfg.n_ctrl)
    for i in range(inst.N):
        V, Q = orc.single_envelope_eval(i, ctrl_d)
        ctrl_V += V
        ctrl_Q += Q
    singles_V = [[orc.value((i,), d) for d in grid] for i in range(inst.N)]
    singles_Q = [[orc.solve((i,), d)["Q"] for d in grid] for i in range(inst.N)]

    counters = dict(orc.dump_state()["counters"])
    result = dict(
        config=cfg.to_dict(),
        seed=seed,
        cap=cap,
        n_plants=inst.N,
        u_dmax=u_dmax.tolist(),
        V0=V0.tolist(),
        kappa_base=kappa_base,
        kappas=kappas,
        kappa_factors=list(cfg.kappa_factors),
        Q_solo_c0=Q_solo_c0,
        phi_scale=float(phi_scale),
        grid=grid,
        singles=dict(V=singles_V, Q=singles_Q),
        control=dict(deltas=ctrl_d.tolist(), W=ctrl_V.tolist(), Q=ctrl_Q.tolist()),
        records=sorted(state["records"], key=lambda r: (r["delta"], r["kappa_index"])),
        solves=[dict(S=list(S), delta=d, value=s["value"], bound=s["bound"], Q=s["Q"],
                     y=s["y"], optimal=s["optimal"])
                for (S, d), s in sorted(orc.exact.items())],
        stats=dict(
            n_milp=counters["n_milp"],
            n_milp_single=counters["n_milp_single"],
            n_milp_coal=counters["n_milp_coal"],
            n_nonoptimal=counters["n_nonoptimal"],
            max_gap=counters["max_gap"],
            n_coalitions=len(all_coal),
            share_coalitions_size_cap_in_partitions=None,
        ),
        timing=dict(wall_time_s=t_prev + time.perf_counter() - t_start,
                    milp_time_s=counters["milp_time"], n_lp=counters["n_lp"]),
    )
    # Share of partition coalitions at the size cap (over all records).
    tot = sum(len(r["sizes"]) for r in state["records"])
    at_cap = sum(r["n_cap"] for r in state["records"])
    result["stats"]["share_coalitions_size_cap_in_partitions"] = (at_cap / tot) if tot else None
    _atomic_write(final, result)
    if partial.exists():
        partial.unlink()
    return final


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="base", choices=sorted(CONFIGS))
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--cap", type=int, default=4)
    ap.add_argument("--out", default=None, help="output directory (default results/raw/<config>_cap<cap>)")
    ap.add_argument("--singles-only", action="store_true",
                    help="only the control stage; the checkpoint is kept for a later full run")
    ap.add_argument("--large-kappa-only", action="store_true",
                    help="stop (keeping the checkpoint) before the small kappas")
    args = ap.parse_args()
    out = Path(args.out) if args.out else ROOT / "results" / "raw" / f"{args.config}_cap{args.cap}"
    path = run(CONFIGS[args.config], args.seed, args.cap, out, singles_only=args.singles_only,
               large_kappa_only=args.large_kappa_only)
    print(path)


if __name__ == "__main__":
    main()
