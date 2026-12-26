"""Run many seeds of one config in a subprocess pool.

Usage: python experiments/run_all.py --config base --seeds 0-19 --jobs 4 [--cap 4]
Logs go to results/logs/<config>_cap<cap>_seed_XXX.log.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def parse_seeds(text: str) -> list[int]:
    if "-" in text:
        a, b = text.split("-")
        return list(range(int(a), int(b) + 1))
    return [int(s) for s in text.split(",")]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="base")
    ap.add_argument("--seeds", default="0-19")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--cap", type=int, default=4)
    ap.add_argument("--singles-only", action="store_true")
    ap.add_argument("--large-kappa-only", action="store_true")
    args = ap.parse_args()
    logs = ROOT / "results" / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

    def job(seed: int) -> tuple[int, int]:
        log = logs / f"{args.config}_cap{args.cap}_seed_{seed:03d}.log"
        with open(log, "a") as fh:
            rc = subprocess.call(
                [sys.executable, str(ROOT / "experiments" / "run_seed.py"),
                 "--config", args.config, "--seed", str(seed), "--cap", str(args.cap)]
                + (["--singles-only"] if args.singles_only else [])
                + (["--large-kappa-only"] if args.large_kappa_only else []),
                stdout=fh, stderr=subprocess.STDOUT, env=env)
        return seed, rc

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for seed, rc in pool.map(job, parse_seeds(args.seeds)):
            print(f"seed {seed:03d} exit {rc}", flush=True)


if __name__ == "__main__":
    main()
