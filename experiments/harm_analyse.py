"""Apply the decision rule of protocol_v2.md and write results/harm_summary.json.

Usage: python experiments/harm_analyse.py [--cap 4]
Runs whose seeds are not all finished get no verdict.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "experiments")]

import matplotlib.pyplot as plt  # noqa: E402  (backend set in analyse)
from analyse import load  # noqa: E402
from ally.equilibrium import find_blocks  # noqa: E402
from ally.harm import harm_cell  # noqa: E402
from ally.instance import CONFIGS  # noqa: E402

GAP = 1e-4  # relative tolerance of the coalition solver
RUNS = {"harm_base": range(100, 140), **{f"harm_{n}": range(100, 120)
                                         for n in ("h3", "cv5", "tbo", "dmax8", "n14")}}


def evaluate(name: str, cap: int) -> dict | None:
    cfg = CONFIGS[name]
    data = load(ROOT / "results" / "raw" / f"{name}_cap{cap}", cfg, False)
    if not data:
        return None
    grid, r = np.asarray(cfg.grid), np.geomspace(cfg.phi_lo, cfg.phi_hi, cfg.n_phi)
    nK, n = len(cfg.kappa_factors), len(data)
    keys = ("h", "benefit", "stable", "open", "direct", "spread_loss", "excess_allow", "excess_ban", "d", "e",
            "top", "h_q")
    A = {k: np.zeros((n, nK, len(r))) for k in keys}
    mono, sizes, empty = [0, 0], np.zeros((nK, cap + 1)), np.zeros(nK)
    for s, sd in enumerate(data):
        for k in range(nK):
            rec = sd["tab"][k]
            W, Q, cg = (np.array([x[y] for x in rec]) for y in ("W", "Q", "core_gap"))
            mono[0] += int((np.diff(W) < -1e-4 * W[1:]).sum())
            mono[1] += int((np.diff(Q) > 1e-6).sum())
            empty[k] += np.mean(cg > 1e-3 * W) / n
            top = np.array([sum(z for z in x["sizes"] if z == cap) / cfg.N for x in rec])
            for x in rec:
                for z in x["sizes"]:
                    sizes[k, z] += z / (n * len(rec) * cfg.N)
            for q, x in enumerate(r):
                args = (sd["cd"], sd["cW"], sd["cQ"], x * sd["phi_scale"], cfg.c0, cfg.dmax)
                opt = dict(cQhi=sd["cQhi"], gap=GAP)
                c = harm_cell(grid, W, Q, cg, *args, **opt)
                c["top"] = top[c["lo"]:c["hi"] + 1].mean()
                c["h_q"] = harm_cell(grid, W, 1.03 * Q, cg, *args, **opt)["h"]
                for y in keys:
                    A[y][s, k, q] = c[y]
    st = A["stable"] > 0
    tests = dict(harmful=(A["h"] >= .01) & st, harmful_any_stability=A["h"] >= .01,
                 positive=(A["h"] > 0) & st, positive_any_stability=A["h"] > 0,
                 harmful_volume_plus_3pct=(A["h_q"] >= .01) & st,
                 benefit=A["benefit"] > GAP, benefit_1pct=A["benefit"] >= .01)
    out = dict(name=name, cap=cap, seeds=[d["seed"] for d in data],
               complete=[d["seed"] for d in data] == list(RUNS[name]),
               k=list(cfg.kappa_factors), r=r.tolist(), share={}, blocks={})
    for y, m in tests.items():
        out["share"][y] = m.mean(0).tolist()
        f, b = find_blocks(m.mean(0), thr=.5, nk=2, nphi=4)
        out["blocks"][y] = dict(found=bool(f), cells=None if b is None else list(map(int, b)))
    for y in ("h", "direct", "spread_loss", "excess_allow", "excess_ban", "d", "e"):
        out["median_" + y] = np.median(A[y], 0).tolist()
    out["max_h"] = A["h"].max(0).tolist()
    b = out["blocks"]["harmful"]["cells"]
    out["share_plants_in_largest_size_in_block"] = (
        None if b is None else float(A["top"][:, b[0]:b[1] + 1, b[2]:b[3] + 1].mean()))
    hm = tests["harmful"]
    out["open_share_when_harmful"] = float(A["open"][hm].mean()) if hm.any() else None
    out.update(W_violations=mono[0], Q_violations=mono[1], share_plants_by_size=sizes.tolist(),
               share_gap_above_tolerance=empty.tolist(),
               n_milp=int(sum(d["stats"]["n_milp"] for d in data)),
               n_nonoptimal=int(sum(d["stats"]["n_nonoptimal"] for d in data)))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cap", type=int, default=4)
    cap = ap.parse_args().cap
    runs = {n: x for n in RUNS if (x := evaluate(n, cap)) is not None}
    done = len(runs) == len(RUNS) and all(x["complete"] for x in runs.values())
    if cap == 4 and not done:
        raise SystemExit("not all runs are complete; nothing is evaluated: "
                         + str({n: len(x["seeds"]) for n, x in runs.items()}))
    bad = {n: x["n_nonoptimal"] for n, x in runs.items() if x["n_nonoptimal"]}
    if bad:
        raise SystemExit(f"solve these to the full tolerance first: {bad}")
    c1 = runs["harm_base"]["blocks"]["harmful"]["found"] if "harm_base" in runs else None
    c2 = sum(x["blocks"]["positive"]["found"] for n, x in runs.items() if n != "harm_base")
    verdict = "none (incomplete)"
    if done and cap == 4:
        verdict = "NO-GO" if not c1 else ("GO" if c2 >= 3 else "NARROW")
    tag = "" if cap == 4 else f"_cap{cap}"
    (ROOT / "results" / f"harm_summary{tag}.json").write_text(json.dumps(
        dict(verdict=verdict, C1=c1, C2_runs_with_block=c2, runs=runs), indent=1))

    fig, ax = plt.subplots(len(runs), 2, figsize=(9, 1.9 * len(runs) + .8), squeeze=False,
                           sharex=True, constrained_layout=True)
    for row, (n, x) in zip(ax, runs.items()):
        r = np.array(x["r"])
        for a, y, t in ((row[0], "harmful", "cost higher by at least 1%"), (row[1], "benefit_1pct", "cost lower by at least 1%")):
            im = a.imshow(x["share"][y], origin="lower", aspect="auto", vmin=0, vmax=1, cmap="Blues")
            a.set_title(f"{n[5:]} ({len(x['seeds'])} seeds): {t}", loc="left", fontsize=9)
            a.set_yticks(range(len(x["k"])), [f"{v:g}" for v in x["k"]], fontsize=7)
            tk = (.005, .01, .02, .05, .1, .2, .5, 1)
            a.set_xticks([int(np.argmin(abs(r - v))) for v in tk], [f"{v:g}" for v in tk])
        row[0].set_ylabel("k")
    for a in ax[-1]:
        a.set_xlabel("relative intermediary cost r")
    fig.colorbar(im, ax=ax, label="share of seeds", shrink=.4)
    (ROOT / "results" / "figures").mkdir(exist_ok=True)
    fig.savefig(ROOT / "results" / "figures" / f"harm_map{tag}.png", dpi=200)

    print("verdict", verdict, "| C1", c1, "| C2 runs", c2)
    np.set_printoptions(precision=2, suppress=True, linewidth=230)
    for n, x in runs.items():
        print(n, "seeds", len(x["seeds"]), "complete", x["complete"], {y: b["cells"] for y, b in x["blocks"].items()},
              "largest size", x["share_plants_in_largest_size_in_block"], "open", x["open_share_when_harmful"], "viol", x["W_violations"], x["Q_violations"], "nonopt", x["n_nonoptimal"])


if __name__ == "__main__":
    main()
