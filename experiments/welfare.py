"""Post-hoc, exploratory: is total cost higher when alliances are allowed?

Not part of the go/no-go rule. For each seed, kappa and phi, compares the cheapest
equilibrium with alliances to the cheapest one without. Certified "harm" uses
only valid bounds: a lower bound on the first and an upper bound on the second.
Usage: python experiments/welfare.py --config fine --cap 4
"""
import argparse
import json
from pathlib import Path

import numpy as np

from analyse import load
from ally.equilibrium import gap_bounds
from ally.instance import CONFIGS

ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--config", default="fine")
ap.add_argument("--cap", type=int, default=4)
a = ap.parse_args()
cfg = CONFIGS[a.config]
data = load(ROOT / "results" / "raw" / f"{a.config}_cap{a.cap}", cfg, False)
grid, r = np.asarray(cfg.grid), np.geomspace(cfg.phi_lo, cfg.phi_hi, cfg.n_phi)
nK = len(cfg.kappa_factors)
shape = (len(data), nK, len(r))
lo_diff, hi_diff, worst, d_t, d_c = (np.zeros(shape) for _ in range(5))
for s, sd in enumerate(data):
    for q, x in enumerate(r):
        phi = x * sd["phi_scale"]
        c = gap_bounds(sd["cd"], sd["cW"], sd["cQ"], phi, cfg.c0, cfg.dmax)
        cW = sd["cW"]
        for k in range(nK):
            W = np.array([y["W"] for y in sd["tab"][k]])
            Q = np.array([y["Q"] for y in sd["tab"][k]])
            t = gap_bounds(grid, W, Q, phi, cfg.c0, cfg.dmax)
            ref = cW[c["k"]]
            lo_diff[s, k, q] = (W[t["lo"]] - cW[c["k"]]) / ref   # certified lower bound
            hi_diff[s, k, q] = (W[t["k"]] - cW[c["lo"]]) / ref   # certified upper bound
            worst[s, k, q] = (W[t["hi"]] - cW[c["j"]]) / ref     # upper bound, worst equilibria
            d_t[s, k, q], d_c[s, k, q] = grid[t["k"]], sd["cd"][c["k"]]
out = dict(config=a.config, cap=a.cap, seeds=[s["seed"] for s in data], r=r.tolist(),
           kappa_factors=list(cfg.kappa_factors),
           share_harm=(lo_diff > 0).mean(0).tolist(),
           share_harm_1pct=(lo_diff >= .01).mean(0).tolist(),
           share_benefit=(hi_diff < 0).mean(0).tolist(),
           median_change_lower=np.median(lo_diff, 0).tolist(),
           median_change_upper=np.median(hi_diff, 0).tolist(),
           max_change_lower=lo_diff.max(0).tolist(),
           median_worst_change_upper=np.median(worst, 0).tolist(),
           median_delta_alliances=np.median(d_t, 0).tolist(),
           median_delta_control=np.median(d_c, 0).tolist())
(ROOT / "results" / f"welfare_{a.config}_cap{a.cap}.json").write_text(json.dumps(out, indent=1))
if __name__ == "__main__":
    np.set_printoptions(precision=3, suppress=True, linewidth=220)
    z = slice(10, 28)
    print("r", r[z])
    for key in ("share_harm", "share_harm_1pct", "share_benefit", "median_change_lower", "median_change_upper",
                "max_change_lower", "median_worst_change_upper", "median_delta_alliances", "median_delta_control"):
        print(key)
        print(np.array(out[key])[:, z])
