"""Exploratory look at the protocol v3 decision runs. Written after the results were seen; nothing
here is part of the frozen decision rule.

Usage: python experiments/stay_explore.py   ->  results/stay_explore.txt
"""
from pathlib import Path
from statistics import median

import numpy as np
from stay_analyse import DELTA, GAMMAS, ROOT, _usable, analyse, load_pairs
import json

raw = ROOT / "results" / "raw"
groups, missing = load_pairs(raw, range(200, 230))
summ = analyse(groups, missing)
left = {tuple(k) for k in summ["left_out"]}
counted = [k for k in groups if k not in left]
E = {k: {e["kappa"]: e for e in per.values()} for k, per in groups.items()}
KAP = (0.25, 0.5, 1.0, 2.0, 4.0)
out = []


def gset(e, dl=DELTA):
    """All g* values consistent with incumbent and bound of each STAY cell."""
    res = []
    for g in GAMMAS:
        c = e["cells"][("stay", g, dl)]
        if c["S"] >= 0.5 * e["S_IR"]:
            return res + [g]
        if c["status"] != "Optimal" and c["S_ub"] >= 0.5 * e["S_IR"]:
            res.append(g)
    return res + [16]


out.append("1. Counted pairs not usable for C1: g* values allowed by incumbent and bound")
for dl in (0.0, DELTA, 0.01):
    lo = {k: gset(E[k][0.25], dl) for k in counted}
    hi = {k: gset(E[k][4.0], dl) for k in counted}
    if dl == DELTA:
        for k in counted:
            if not all(E[k][q]["cells"][("stay", g, dl)]["ok"] for q in (0.25, 4.0) for g in GAMMAS):
                out.append(f"  pair {k}: g*(0.25) in {lo[k]}, g*(4) in {hi[k]}")
    sure = sum(max(hi[k]) < min(lo[k]) for k in counted)
    maybe = sum(max(hi[k]) > min(lo[k]) for k in counted)
    out.append(f"  delta {dl}: g*(4) < g*(0.25) for certain in {sure} of {len(counted)}, "
               f"g*(4) > g*(0.25) possible in at most {maybe}")

out.append("2. S_IR / sum V over all 90 pairs: median, share of pairs >= 0.5%")
for q in KAP:
    r = [E[k][q]["S_IR"] / E[k][q]["sumV"] for k in E]
    rc = [E[k][q]["S_IR"] / E[k][q]["sumV"] for k in counted]
    out.append(f"  kappa {q}: all {median(r):.4f}, {np.mean([x >= .005 for x in r]):.2f}; counted {median(rc):.4f}")

out.append("3. Same C1 count, all pairs with S_IR >= 0.5% at kappa 0.25 and 4 only")
ks = [k for k in E if all(E[k][q]["S_IR"] >= .005 * E[k][q]["sumV"] for q in (.25, 4.0))]
out.append(f"  n {len(ks)}: lower for certain {sum(max(gset(E[k][4.0])) < min(gset(E[k][.25])) for k in ks)}")

out.append("4. STAY kept share at gamma 0.5 against S_IR / sum V, cells with S_IR >= 0.5%, all pairs")
bins = [.005, .01, .02, .04, .08, 1]
for q in KAP:
    row = []
    for a, b in zip(bins, bins[1:]):
        v = [e["cells"][("stay", .5, DELTA)]["S"] / e["S_IR"] for k in E for e in [E[k][q]]
             if a <= e["S_IR"] / e["sumV"] < b and _usable(e["cells"][("stay", .5, DELTA)], e["S_IR"])]
        row.append(f"[{a},{b}) n={len(v)} med={median(v):.2f}" if v else f"[{a},{b}) n=0")
    out.append(f"  kappa {q}: " + "; ".join(row))

out.append("5. Plans of STAY at gamma 0.5, 8 (counted pairs): median lot size, largest hour debt")
rec = {}
for cfg in ("stay_k025", "stay_k05", "stay_k1", "stay_k2", "stay_k4"):
    for s in range(200, 230):
        d = json.loads((raw / cfg / f"seed_{s:03d}.json").read_text())
        for r in d["pairs"]:
            if (s, r["i"], r["j"]) in counted:
                for g in ("0.5", "8.0"):
                    e = r["arms"][g]["stay"]
                    rec.setdefault((d["kappa"], g), []).append(((e["lot_0"] + e["lot_1"]) / 2, e["debt"]))
for k, v in rec.items():
    out.append(f"  kappa {k[0]} gamma {k[1]}: lot {median(x[0] for x in v):.1f}, debt {median(x[1] for x in v):.1f}")

out.append("6. Kept share when leaving costs 0, 0.1%, 1% (STAY, median over usable counted cells)")
for q in (.25, 4.0):
    for g in GAMMAS:
        z = []
        for dl in (0.0, DELTA, .01):
            v = [E[k][q]["cells"][("stay", g, dl)] for k in counted]
            v = [c["S"] / E[k][q]["S_IR"] for k, c in zip(counted, v) if c["ok"]]
            z.append(f"{median(v):.3f}")
        out.append(f"  kappa {q} gamma {g}: " + " ".join(z))
out.append("7. AVG at kappa 1: median breakage (share of the larger V)")
for g in GAMMAS:
    out.append(f"  gamma {g}: {median(E[k][1.0]['cells'][('avg', g, DELTA)]['breakage'] for k in counted):.3f}")
out.append("8. FAIR / STAY (median, share of pairs losing half or more), counted, usable, S_STAY > 1% S_IR")
for q in (.25, 1.0, 4.0):
    for g in GAMMAS:
        v = []
        for k in counted:
            a, b = (E[k][q]["cells"][(m, g, DELTA)] for m in ("fair", "stay"))
            if a["ok"] and b["ok"] and b["S"] > .01 * E[k][q]["S_IR"]:
                v.append(a["S"] / b["S"])
        out.append(f"  kappa {q} gamma {g}: n {len(v)}, {median(v):.3f}, {np.mean([x <= .5 for x in v]):.2f}")
text = "\n".join(out) + "\n"
(ROOT / "results" / "stay_explore.txt").write_text(text)
print(text)
