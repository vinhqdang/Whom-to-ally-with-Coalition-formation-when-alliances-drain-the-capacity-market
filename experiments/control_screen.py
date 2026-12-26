"""Control (no coalitions) on its own: for which phi can the GO rule still hold?

Criterion 2 needs control gapUB < 1%, which does not depend on kappa. GO needs
4 adjacent phi values where this holds for more than half of the seeds.
Reads final or checkpoint seed files and writes results/control_<config>.json.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ally.equilibrium import gap_bounds  # noqa: E402
from ally.instance import CONFIGS, generate  # noqa: E402
from ally.oracle import Oracle  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--config", default="base")
ap.add_argument("--seeds", type=int, default=20)
args = ap.parse_args()
cfg = CONFIGS[args.config]
r = np.geomspace(cfg.phi_lo, cfg.phi_hi, cfg.n_phi)
raw = ROOT / "results" / "raw" / f"{args.config}_cap4"
grid = np.linspace(cfg.c0, cfg.dmax, cfg.n_ctrl)
LB, UB, Qs, Ws, seeds = [], [], [], [], []
for s in range(args.seeds):
    fin, par = raw / f"seed_{s:03d}.json", raw / f"seed_{s:03d}.partial.json"
    if fin.exists():
        c = json.loads(fin.read_text())["control"]
        W, Q = np.array(c["W"]), np.array(c["Q"])
    elif par.exists():
        orc = Oracle(generate(cfg, s))
        orc.load_state(json.loads(par.read_text())["oracle"])
        V = [orc.single_envelope_eval(i, grid) for i in range(cfg.N)]
        W, Q = sum(v for v, _ in V), sum(q for _, q in V)
    else:
        continue
    b = [gap_bounds(grid, W, Q, x * (cfg.dmax - cfg.c0) * Q[0], cfg.c0, cfg.dmax) for x in r]
    LB.append([x["gapLB"] for x in b])
    UB.append([x["gapUB"] for x in b])
    Qs.append(Q)
    Ws.append(W)
    seeds.append(s)
LB, UB, Qs, Ws = map(np.array, (LB, UB, Qs, Ws))
clear = (UB < 0.01).mean(0)
out = dict(config=args.config, seeds=seeds, r=r.tolist(), share_control_clear=clear.tolist(),
           share_control_multiple=(LB >= 0.01).mean(0).tolist(),
           median_gapLB=np.median(LB, 0).tolist(), delta=grid.tolist(),
           mean_Q=Qs.mean(0).tolist(), max_Q_increase=float(np.diff(Qs, axis=1).max()),
           total_cost_rise_c0_to_dmax=((Ws[:, -1] - Ws[:, 0]) / Ws[:, 0]).tolist())
(ROOT / "results" / f"control_{args.config}.json").write_text(json.dumps(out, indent=1))
print("seeds", len(seeds), "max Q increase", out["max_Q_increase"])
for x, c, m, g in zip(r, clear, out["share_control_multiple"], out["median_gapLB"]):
    print(f"r={x:.4f} control clear {c:.2f}  control multiple {m:.2f}  median gapLB {g:.4f}")
print("mean Q at", [(round(grid[k], 2), round(Qs.mean(0)[k], 1)) for k in range(0, 200, 20)])
print("W rise", np.round(out["total_cost_rise_c0_to_dmax"], 3))
