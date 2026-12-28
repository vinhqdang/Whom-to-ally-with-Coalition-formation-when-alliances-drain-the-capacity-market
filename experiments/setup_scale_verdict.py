"""Verdict of the setup-cost sweep, as fixed in results/setup_scale/plan.md. Usage: python experiments/setup_scale_verdict.py"""
import glob
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "setup_scale"
KAP = (0.0, 0.02, 0.1, 0.25, 1.0, 4.0, 16.0)
MID, ENDS = (0.1, 0.25, 1.0, 4.0), (0.02, 16.0)


def d_at(c, share, key):
    """Smallest grid leaving cost with key/S_IR >= share, as (share of stand-alone cost, amount)."""
    for d in sorted(map(float, c["stay"])):
        v = c["stay"][next(k for k in c["stay"] if float(k) == d)][key]
        if v is not None and v >= share * c["S_IR"]:
            return d, d * c["sumV"]
    return np.inf, np.inf


lines = []
for setting in ("base", "tight"):
    cells = {}
    for f in sorted(glob.glob(str(OUT / f"{setting}_seed_*.json"))):
        data = json.loads(Path(f).read_text())
        for c in data["cells"]:
            cells[(data["seed"], c["i"], c["kappa"])] = c
    pairs = sorted({k[:2] for k in cells})
    ok = lambda p, k: cells[p + (k,)]["share_IR"] >= 0.005 and cells[p + (k,)]["stay"]
    lines.append(f"== {setting}: {len(pairs)} pairs")
    lines.append("kappa  counted  gain%   kept share at delta 0 .001 .003 .01 .03 .1 .3 | median amount d50 (incumbents) | d50 open")
    for k in KAP:
        P = [p for p in pairs if ok(p, k)]
        gain = np.median([100 * cells[p + (k,)]["share_IR"] for p in pairs])
        if not P:
            lines.append(f"{k:5} {0:6} {gain:8.2f}")
            continue
        sh = np.median([[max(cells[p + (k,)]["stay"][d]["S_inc"], 0) / cells[p + (k,)]["S_IR"]
                         for d in sorted(cells[p + (k,)]["stay"], key=float)] for p in P], axis=0)
        hi = [d_at(cells[p + (k,)], .5, "S_inc")[1] for p in P]
        op = sum(d_at(cells[p + (k,)], .5, "S_inc") != d_at(cells[p + (k,)], .5, "S_ub") for p in P)
        lines.append(f"{k:5} {len(P):6} {gain:8.2f}   " + " ".join(f"{x:.2f}" for x in sh) + f" | {np.median(hi):8.1f} | {op}")
    for group, name in ((ENDS + MID, "counted at every kappa from 0.02"), ((0.1, 0.25, 1.0, 4.0, 16.0), "counted from 0.1")):
        P = [p for p in pairs if all(ok(p, k) for k in group)]
        lines.append(f"{name}: {len(P)} pairs")
        for key in ("S_inc", "S_ub"):
            med = {k: float(np.median([d_at(cells[p + (k,)], .5, key)[1] for p in P])) if P else None for k in sorted(group)}
            lines.append(f"  median amount, {key}: {med}")
            if P and set(ENDS) <= set(group):
                up = max(med[k] for k in MID) > max(med[k] for k in ENDS)
                lines.append(f"  middle above both ends: {up}")
        for p in P:
            lines.append(f"    {p} " + " ".join("{:.0f}..{:.0f}".format(d_at(cells[p + (k,)], .5, "S_ub")[1], d_at(cells[p + (k,)], .5, "S_inc")[1]) for k in sorted(group)))
print("\n".join(lines))
(OUT / "verdict.txt").write_text("\n".join(lines) + "\n")
