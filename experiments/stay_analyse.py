"""Protocol v3 analysis (experiments/protocol_v3.md, sections 4 and 5).

Reads results/raw/<config>/seed_XXX.json (written by stay_run.py), groups the pairs by
(seed, i, j) across kappa, applies the counting rule, the time-limit exclusion, the kept
shares A, the durability threshold g*, criteria C1-C4 and the verdict, and writes
  results/stay_summary.json and results/stay_report.md.

Usage: python experiments/stay_analyse.py [--seeds 200-229] [--raw results/raw] [--out results]
Only the given seeds are read. If any seed of any config is missing or not done, there is no
verdict (INCOMPLETE).
"""
import argparse
import json
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]

GAMMAS = (0.5, 1.0, 2.0, 4.0, 8.0)
KAPPAS = {"stay_k025": 0.25, "stay_k05": 0.5, "stay_k1": 1.0, "stay_k2": 2.0, "stay_k4": 4.0}
DELTA = 0.001
GAP_LIMIT = 0.05          # a time-limit solve with gap above 5% of S_IR is unusable
COUNT_LIMIT = 0.005       # a pair counts if S_IR >= 0.5% of sum V at every kappa
MIN_COUNTED = 30
NOISE = 0.01              # C4: S_STAY and the loss must exceed 1% of S_IR (solver gap 0.5%)
NOT_REACHED = 16


def _usable(cell, S_ir):
    """A cell is usable if it is optimal, or stopped at the time limit with gap <= 5% of S_IR."""
    if cell is None or cell.get("S") is None:
        return False
    if cell.get("status") == "Optimal":
        return True
    ub = cell.get("S_ub")
    if ub is None:
        return False
    return (ub - cell["S"]) <= GAP_LIMIT * S_ir


def load_pairs(raw_root, seeds):
    """Pair records of the given seeds grouped by (seed, i, j); each entry holds one kappa.
    Returns (groups, missing), missing = list of config/seed without a finished file."""
    groups = {}
    missing = []
    for cfg, kappa in KAPPAS.items():
        for seed in seeds:
            f = Path(raw_root) / cfg / f"seed_{seed:03d}.json"
            d = json.loads(f.read_text()) if f.exists() else {}
            if not d.get("done"):
                missing.append(f"{cfg}/{seed}")
                continue
            for rec in d["pairs"]:
                key = (d["seed"], rec["i"], rec["j"])
                S_ir = rec["ir"]["S_inc"] or 0.0
                entry = dict(kappa=kappa, sumV=rec["sumV"], S_IR=S_ir,
                             IR_ok=_usable(dict(S=rec["ir"]["S_inc"], S_ub=rec["ir"]["S_ub"],
                                                status=rec["ir"]["status"]), S_ir),
                             cells={})
                for g, arms in rec["arms"].items():
                    for arm, e in arms.items():
                        entry["cells"][(arm, float(g), DELTA)] = dict(
                            S=e["S_inc"], S_ub=e["S_ub"], status=e["status"],
                            breakage=e.get("breakage"), ok=None)
                for dk, gd in rec.get("delta", {}).items():
                    for g, arms in gd.items():
                        for arm, e in arms.items():
                            entry["cells"][(arm, float(g), float(dk))] = dict(
                                S=e["S_inc"], S_ub=e["S_ub"], status=e["status"],
                                breakage=e.get("breakage"), ok=None)
                groups.setdefault(key, {})[cfg] = entry
    return groups, missing


def analyse(groups, missing=()):
    """groups: {key: {kappa_value: entry}} with entries as produced by load_pairs (kappa given
    by the 'kappa' field). Returns the summary dict."""
    by_kappa = {}
    for key, per in groups.items():
        ent = {e["kappa"]: e for e in per.values()}
        for e in ent.values():
            for c in e["cells"].values():
                c["ok"] = _usable(c, e["S_IR"])
        by_kappa[key] = ent
    kappas = sorted(KAPPAS.values())

    # counting: IR usable and S_IR >= 0.5% of sum V at every kappa of the protocol
    counted = []
    left_out = []
    for key, ent in by_kappa.items():
        if len(ent) < len(kappas):
            left_out.append(key)
            continue
        ok = all(e["IR_ok"] and e["S_IR"] >= COUNT_LIMIT * e["sumV"] for e in ent.values())
        (counted if ok else left_out).append(key)

    def S_of(key, k, arm, g, dl=DELTA):
        e = by_kappa[key][k]
        return e["cells"].get((arm, g, dl))

    def A_of(key, k, arm, g, dl=DELTA):
        c = S_of(key, k, arm, g, dl)
        ir = by_kappa[key][k]["S_IR"]
        return None if c is None or c["S"] is None or ir <= 0 else c["S"] / ir

    def usable(key, k, arm, g, dl=DELTA):
        c = S_of(key, k, arm, g, dl)
        return c is not None and c["ok"]

    def gstar(k, arm, keys, dl=DELTA):
        """smallest gamma with A >= 50%, per pair; NOT_REACHED if none. Returns {key: g*}
        for the pairs whose cells are usable."""
        out = {}
        for key in keys:
            if not all(usable(key, k, arm, g, dl) for g in GAMMAS):
                continue
            val = NOT_REACHED
            for g in GAMMAS:
                a = A_of(key, k, arm, g, dl)
                if a is not None and a >= 0.5:
                    val = g
                    break
            out[key] = val
        return out

    def c1(dl, hi_k=4.0, lo_k=0.25, reversed_=False):
        keys = counted
        gh = gstar(hi_k, "stay", keys, dl)
        gl = gstar(lo_k, "stay", keys, dl)
        both = [k for k in keys if k in gh and k in gl]
        n = len(both)
        if reversed_:
            gt = sum(gl[k] > gh[k] for k in both)
            lt = sum(gl[k] < gh[k] for k in both)
        else:
            gt = sum(gh[k] > gl[k] for k in both)
            lt = sum(gh[k] < gl[k] for k in both)
        holds = n > 0 and gt / n >= 0.6 and lt / n <= 0.15
        return dict(n=n, greater=gt, less=lt, holds=bool(holds))

    def best_gamma(test_fn, keys, k, minimum_share):
        """True if there is one gamma where the test holds in at least the given share."""
        res = {}
        for g in GAMMAS:
            hits, den = 0, 0
            for key in keys:
                r = test_fn(key, g)
                if r is None:
                    continue
                den += 1
                hits += bool(r)
            share = hits / den if den else 0.0
            res[g] = dict(hits=hits, den=den, share=share, holds=bool(den and share >= minimum_share))
        return res

    def c2_test(key, g):
        if not (usable(key, 4.0, "cap", g) and usable(key, 4.0, "stay", g)):
            return None
        return (A_of(key, 4.0, "cap", g) - A_of(key, 4.0, "stay", g)) >= 0.10

    def c3_test(key, g):
        c = S_of(key, 1.0, "avg", g)
        if c is None or not c["ok"] or c["breakage"] is None:
            return None
        return c["breakage"] >= 0.01

    def c4_test(key, g):
        if not (usable(key, 1.0, "fair", g) and usable(key, 1.0, "stay", g)):
            return None
        s_st = S_of(key, 1.0, "stay", g)["S"]
        if s_st <= NOISE * by_kappa[key][1.0]["S_IR"]:
            return None
        s_f = S_of(key, 1.0, "fair", g)["S"]
        return s_f <= 0.95 * s_st and s_st - s_f > NOISE * by_kappa[key][1.0]["S_IR"]

    n_counted = len(counted)
    C1 = c1(DELTA)
    C1_rev = c1(DELTA, reversed_=True)
    C2 = best_gamma(c2_test, counted, 4.0, 0.5)
    C3 = best_gamma(c3_test, counted, 1.0, 0.5)
    C4_res = best_gamma(c4_test, counted, 1.0, 0.25)
    c2_holds = any(v["holds"] for v in C2.values())
    c3_holds = any(v["holds"] for v in C3.values())
    c4_holds = any(v["holds"] for v in C4_res.values())

    if missing:
        verdict = "INCOMPLETE"
    elif C1["n"] < MIN_COUNTED:      # counted pairs with usable cells for C1
        verdict = "INCONCLUSIVE"
    elif C1["holds"] and c2_holds:
        verdict = "GO"
    elif C1_rev["holds"]:
        verdict = "REVERSE"
    else:
        verdict = "NO-GO"

    delta_sens = {}
    for dl in (0.0, 0.01):
        d_hi = c1(dl)
        d_rev = c1(dl, reversed_=True)
        delta_sens[str(dl)] = dict(C1=d_hi, C1_reversed=d_rev,
                                   differs=(d_hi["holds"] != C1["holds"]
                                            or d_rev["holds"] != C1_rev["holds"]))

    table = {}
    for k in kappas:
        for arm in ("stay", "cap", "avg", "fair"):
            for g in GAMMAS:
                vals = [A_of(key, k, arm, g) for key in counted if usable(key, k, arm, g)]
                if vals:
                    vals.sort()
                    table[f"{k}|{arm}|{g}"] = dict(n=len(vals), median=median(vals),
                                                   mean=sum(vals) / len(vals))
    gstars = {}
    for k in kappas:
        for arm in ("stay", "cap", "avg", "fair"):
            gs = gstar(k, arm, counted)
            if gs:
                gstars[f"{k}|{arm}"] = dict(n=len(gs), values=sorted(gs.values()))

    unusable = {}
    for key, ent in by_kappa.items():
        for k, e in ent.items():
            for ck, c in e["cells"].items():
                if not c["ok"]:
                    unusable.setdefault(f"{k}|{ck[0]}|{ck[1]}|{ck[2]}", 0)
                    unusable[f"{k}|{ck[0]}|{ck[1]}|{ck[2]}"] += 1

    return dict(
        n_pairs=len(by_kappa), n_counted=n_counted, n_left_out=len(left_out),
        left_out=[list(k) for k in left_out],
        verdict=verdict, missing=list(missing),
        C1=C1, C1_reversed=C1_rev,
        C2=dict(holds=c2_holds, by_gamma={str(g): v for g, v in C2.items()}),
        C3=dict(holds=c3_holds, by_gamma={str(g): v for g, v in C3.items()}),
        C4=dict(holds=c4_holds, by_gamma={str(g): v for g, v in C4_res.items()}),
        C3_and_C4_decide_verdict=False,
        delta_sensitivity=delta_sens,
        A_table=table,
        g_star=gstars,
        unusable_cells=unusable,
    )


def _report(summary):
    lines = ["# Stay-or-leave pilot: protocol v3 analysis", ""]
    lines.append(f"Pairs: {summary['n_pairs']}; counted: {summary['n_counted']}; "
                 f"left out: {summary['n_left_out']}.")
    lines.append("")
    lines.append(f"**Verdict: {summary['verdict']}**" + (
        " (fewer than 30 usable pairs)" if summary["verdict"] == "INCONCLUSIVE" else ""))
    for dl, v in summary["delta_sensitivity"].items():
        if v["differs"]:
            lines.append(f"The C1 result differs at delta = {dl}: C1 holds={v['C1']['holds']}, "
                         f"reversed holds={v['C1_reversed']['holds']}.")
    if summary["missing"]:
        lines.append(f"Missing or unfinished: {len(summary['missing'])} files.")
    lines.append("")
    c1 = summary["C1"]
    lines.append(f"- C1 (lots matter, delta = 0.1%): holds={c1['holds']} "
                 f"(g*(4) > g*(0.25) in {c1['greater']}, < in {c1['less']}, of {c1['n']})")
    lines.append(f"- C1 with setup levels exchanged: holds={summary['C1_reversed']['holds']}")
    lines.append(f"- C2 (stock, CAP - STAY >= 10 points at kappa 4): holds={summary['C2']['holds']}")
    lines.append(f"- C3 (AVG breakage >= 1% at kappa 1): holds={summary['C3']['holds']} "
                 "(reported only; does not decide GO)")
    lines.append(f"- C4 (FAIR <= 0.95 STAY at kappa 1): holds={summary['C4']['holds']} "
                 "(reported only; does not decide GO)")
    lines.append("")
    lines.append("## Delta sensitivity (C1 at delta = 0 and 1%)")
    for dl, v in summary["delta_sensitivity"].items():
        lines.append(f"- delta {dl}: C1 holds={v['C1']['holds']}, reversed holds="
                     f"{v['C1_reversed']['holds']}, n={v['C1']['n']}")
    lines.append("")
    lines.append("## Kept share A = S_arm / S_IR (median over counted pairs)")
    lines.append("| kappa | arm | gamma | n | median A | mean A |")
    lines.append("|---|---|---|---|---|---|")
    for k, v in summary["A_table"].items():
        kap, arm, g = k.split("|")
        lines.append(f"| {kap} | {arm} | {g} | {v['n']} | {v['median']:.3f} | {v['mean']:.3f} |")
    lines.append("")
    lines.append("## Unusable cells (time limit with gap > 5% of S_IR, or unsolved)")
    if summary["unusable_cells"]:
        for k, v in sorted(summary["unusable_cells"].items()):
            lines.append(f"- {k}: {v}")
    else:
        lines.append("- none")
    lines.append("")
    return "\n".join(lines)


def write_outputs(summary, out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "stay_summary.json").write_text(json.dumps(summary, indent=1, default=str))
    (out / "stay_report.md").write_text(_report(summary))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=str(ROOT / "results" / "raw"))
    ap.add_argument("--out", default=str(ROOT / "results"))
    ap.add_argument("--seeds", default="200-229", help="a-b, inclusive")
    args = ap.parse_args(argv)
    a, b = map(int, args.seeds.split("-"))
    summary = analyse(*load_pairs(args.raw, range(a, b + 1)))
    write_outputs(summary, args.out)
    print(summary["verdict"], summary["n_counted"], flush=True)


if __name__ == "__main__":
    main()
