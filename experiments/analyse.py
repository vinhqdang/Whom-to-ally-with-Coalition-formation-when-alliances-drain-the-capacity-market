"""Apply the go/no-go rule (protocol section 4) and draw the figures.

Usage: python experiments/analyse.py --config base --cap 4
Reads results/raw/<config>_cap<cap>/, writes results/summary_<tag>.json and
results/figures/*_<tag>.png. Checkpoint files are read only with --interim;
kappas that are not finished for every seed are then dropped.
A verdict is issued only for the base config with all 20 seeds and all kappas.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from ally.control import exact_control  # noqa: E402
from ally.equilibrium import F, find_blocks, gap_bounds  # noqa: E402
from ally.instance import CONFIGS, generate  # noqa: E402
from ally.oracle import Oracle  # noqa: E402

THR = 0.01
BLUE, ORANGE, GREY = "#2a78d6", "#d95926", "#6b6a63"


def load(raw_dir: Path, cfg, interim: bool) -> list[dict]:
    """One dict per seed: W, Q, records by [kappa][delta], and the control."""
    out = []
    grid = np.asarray(cfg.grid)
    for p in sorted(raw_dir.glob("seed_*.json")):
        partial = p.name.endswith(".partial.json")
        if partial and not interim:
            continue
        raw = json.loads(p.read_text())
        seed = int(p.name[5:8])
        if partial:
            orc = Oracle(generate(cfg, seed))
            orc.load_state(raw["oracle"])
            cd = np.linspace(cfg.c0, cfg.dmax, cfg.n_ctrl)
            V = [orc.single_envelope_eval(i, cd) for i in range(cfg.N)]
            cW, cQ = sum(v for v, _ in V), sum(q for _, q in V)
            cQhi = cQ
            recs = raw["state"]["records"]
            qs = sum(orc.exact[((i,), cfg.c0)]["Q"] for i in range(cfg.N))
            stats = raw["oracle"]["counters"]
        else:
            c = raw["control"]
            cd = np.asarray(c["deltas"])
            cW, cQ, cQhi = exact_control(generate(cfg, seed), cd)
            stored = json.loads(json.dumps(cfg.to_dict()))
            if raw["config"] != stored or abs(np.asarray(c["W"]) / cW - 1).max() > 5e-4:
                raise SystemExit(f"{p} does not belong to this configuration")
            recs, qs, stats = raw["records"], raw["Q_solo_c0"], raw["stats"]
        tab = [[None] * len(grid) for _ in cfg.kappa_factors]
        for r in recs:
            tab[r["kappa_index"]][int(np.argmin(abs(grid - r["delta"])))] = r
        out.append(dict(seed=seed, tab=tab, cd=cd, cW=cW, cQ=cQ, cQhi=cQhi, stats=stats,
                        phi_scale=(cfg.dmax - cfg.c0) * qs))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="base")
    ap.add_argument("--cap", type=int, default=4)
    ap.add_argument("--interim", action="store_true")
    args = ap.parse_args()
    cfg = CONFIGS[args.config]
    tag = f"{args.config}_cap{args.cap}" + ("_interim" if args.interim else "")
    res = ROOT / "results"
    fig_dir = res / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    data = load(res / "raw" / f"{args.config}_cap{args.cap}", cfg, args.interim)
    ks = [k for k in range(len(cfg.kappa_factors))
          if data and all(None not in s["tab"][k] for s in data)]
    if not ks:
        raise SystemExit("no kappa is complete for every seed found")
    seeds = [s["seed"] for s in data]
    n, nK = len(data), len(ks)
    grid = np.asarray(cfg.grid)
    r = np.geomspace(cfg.phi_lo, cfg.phi_hi, cfg.n_phi)
    fac = [cfg.kappa_factors[k] for k in ks]

    get = lambda key: np.array([[[x[key] for x in s["tab"][k]] for k in ks] for s in data], float)
    W, Q = get("W"), get("Q")                      # seed, kappa, delta
    LB, UB = np.zeros((2, n, nK, len(r)))
    cLB, cUB = np.zeros((2, n, 1, len(r)))
    for a, s in enumerate(data):
        for q, x in enumerate(r):
            phi = x * s["phi_scale"]
            b = gap_bounds(s["cd"], s["cW"], s["cQ"], phi, cfg.c0, cfg.dmax)
            cLB[a, 0, q], cUB[a, 0, q] = b["gapLB"], b["gapUB"]
            for k in range(nK):
                b = gap_bounds(grid, W[a, k], Q[a, k], phi, cfg.c0, cfg.dmax)
                LB[a, k, q], UB[a, k, q] = b["gapLB"], b["gapUB"]

    multiple, clear = LB >= THR, cUB < THR
    tests = dict(
        attributable=multiple & clear,
        multiple_only=multiple,
        weak_criterion2=multiple & (cUB <= 0.5 * LB),
        indeterminate_as_multiple=(UB >= THR) & clear,
    )
    share = {k: v.mean(0) for k, v in tests.items()}
    share["indeterminate"] = ((LB < THR) & (UB >= THR)).mean(0)
    share["control_multiple"] = (cLB >= THR).mean(0)[0]
    share["control_clear"] = clear.mean(0)[0]
    blocks = {}
    for k in tests:
        found, best = find_blocks(share[k], thr=0.5, nk=2, nphi=4)
        blocks[k] = dict(found=bool(found), cells=None if best is None else dict(
            kappa_factor=[fac[best[0]], fac[best[1]]], r=[r[best[2]], r[best[3]]]))
    full = seeds == list(range(20)) and nK == len(cfg.kappa_factors)
    if args.config in ("base", "fine") and args.cap == 4 and full:
        verdict = "GO" if blocks["attributable"]["found"] else "NO-GO"
    else:
        verdict = "none (secondary or incomplete)"

    # Post-hoc diagnostic, not part of the rule: does cooperation widen the
    # range of phi with multiple equilibria, or only move it?
    step = np.log10(r[1] / r[0])
    width, cwidth = multiple.sum(2) * step, (cLB >= THR).sum(2) * step
    centre = lambda m: np.array([[np.log10(r[row]).mean() if row.any() else np.nan
                                  for row in sd] for sd in m])
    ctr, cctr = centre(multiple), centre(cLB >= THR)
    window = dict(
        width_decades_mean=width.mean(0).tolist(), control_width_decades_mean=float(cwidth.mean()),
        share_seeds_wider_than_control=(width > cwidth + 1e-12).mean(0).tolist(),
        share_seeds_with_any=(width > 0).mean(0).tolist(),
        control_share_seeds_with_any=float((cwidth > 0).mean()),
        centre_r_median=(10 ** np.nanmedian(ctr, 0)).tolist(),
        control_centre_r_median=float(10 ** np.nanmedian(cctr)),
        max_gapLB_median=np.median(LB.max(2), 0).tolist(),
        control_max_gapLB_median=float(np.median(cLB.max(2))),
        share_seeds_larger_max_gap=(LB.max(2) > cLB.max(2)).mean(0).tolist())

    gapc, empty = get("core_gap"), 1 - get("core_nonempty")
    sizes = np.zeros((nK, len(grid), args.cap + 1))
    for s in data:
        for a, k in enumerate(ks):
            for d, x in enumerate(s["tab"][k]):
                for z in x["sizes"]:
                    sizes[a, d, z] += z
                sizes[a, d, 1] += cfg.N - sum(x["sizes"])
    sizes /= n * cfg.N                             # share of plants by coalition size

    summary = dict(
        config=args.config, cap=args.cap, seeds=seeds, verdict=verdict, blocks=blocks,
        kappa_factors=fac, r=r.tolist(), delta=grid.tolist(),
        share={k: np.asarray(v).tolist() for k, v in share.items()}, window=window,
        mean_W=W.mean(0).tolist(), mean_Q=Q.mean(0).tolist(),
        core_empty_share=empty.mean(0).tolist(), core_gap_over_W_max=float((gapc / W).max()),
        eps_max=float(get("eps").max()), LP_IP_gap_positive_share=float((gapc > 1e-6 * W).mean()),
        plants_by_coalition_size=sizes.tolist(),
        share_plants_in_cap_coalitions=sizes[..., -1].mean(1).tolist(),
        prop3_screened_share=get("prop3_screened_share").mean(0).tolist(),
        W_increase_violations=int((np.diff(W, axis=2) < -1e-4 * W[..., 1:]).sum()),
        Q_increases=int((np.diff(Q, axis=2) > 1e-6).sum()),
        Q_increase_max_rel=float((np.diff(Q, axis=2) / Q[..., :-1]).max()),
        n_milp=int(sum(s["stats"]["n_milp"] for s in data)),
        n_nonoptimal=int(sum(s["stats"]["n_nonoptimal"] for s in data)),
        max_mip_gap=max(s["stats"]["max_gap"] for s in data))
    (res / f"summary_{tag}.json").write_text(json.dumps(summary, indent=1))

    # ---- figures ----
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    fac_lab = [f"{x:g}" for x in fac]

    def heat(ax, z, xt, xl, title):
        im = ax.imshow(z, aspect="auto", origin="lower", vmin=0, vmax=1, cmap="Blues")
        ax.set_xticks([p for p, _ in xt], [t for _, t in xt])
        ax.set_xlabel(xl)
        ax.set_title(title, loc="left")
        return im

    rt = [(int(np.argmin(abs(r - x))), f"{x:g}") for x in (.005, .01, .02, .05, .1, .2, .5, 1)]
    fig, ax = plt.subplots(3, 1, figsize=(7, 6.2), sharex=True, constrained_layout=True,
                           height_ratios=[nK, nK, 1])
    im = heat(ax[0], share["multiple_only"], rt, "", "Alliances allowed: two equilibria, cost gap at least 1%")
    heat(ax[1], share["attributable"], rt, "", "Same, and absent from the control (decision rule)")
    heat(ax[2], share["control_multiple"][None], rt, "relative intermediary cost r", "Control without alliances")
    for a in ax[:2]:
        a.set_yticks(range(nK), fac_lab)
        a.set_ylabel("coordination cost k")
    ax[2].set_yticks([])
    fig.colorbar(im, ax=ax, label="share of seeds", shrink=.6)
    fig.savefig(fig_dir / f"map_{tag}.png", dpi=200)

    ramp = plt.cm.Blues(np.linspace(.35, 1, nK))[::-1]
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6), constrained_layout=True)
    cd = data[0]["cd"]
    cQ = np.mean([s["cQ"] for s in data], 0)
    for a, f in ((ax[0], lambda d, q: q), (ax[1], lambda d, q: (d - cfg.c0) * q)):
        a.plot(cd, f(cd, cQ), color=ORANGE, lw=2, label="no alliances")
        for k in range(nK):
            a.plot(grid, f(grid, Q.mean(0)[k]), color=ramp[k], lw=1.6, marker="o", ms=3,
                   label=f"k = {fac_lab[k]}")
        a.set_xlabel("half-spread δ")
        a.set_ylim(0)
    ax[0].set_ylabel("mean volume Q (hours)")
    ax[1].set_ylabel("(δ − c0) Q")
    ax[0].legend(frameon=False)
    fig.savefig(fig_dir / f"volume_{tag}.png", dpi=200)

    k = int(np.argmax(share["multiple_only"].max(1)))
    q = int(np.argmax(share["multiple_only"][k]))
    fig, ax = plt.subplots(1, 4, figsize=(11, 3), sharey=True, constrained_layout=True)
    for a, s, w in zip(ax, data, Q[:, k]):
        phi = r[q] * s["phi_scale"]
        a.plot(grid, grid, color=GREY, lw=1, ls="--")
        a.plot(s["cd"], F(s["cQ"], phi, cfg.c0, cfg.dmax), color=ORANGE, lw=1.8, label="no alliances")
        a.plot(grid, F(w, phi, cfg.c0, cfg.dmax), color=BLUE, lw=1.8, marker="o", ms=3,
               label=f"k = {fac_lab[k]}")
        a.set_title(f"seed {s['seed']}", loc="left")
        a.set_xlabel("δ")
    ax[0].set_ylabel("F(δ)")
    ax[0].legend(frameon=False)
    fig.suptitle(f"F(δ) against the 45° line, r = {r[q]:.3f}", x=.01, ha="left")
    fig.savefig(fig_dir / f"F_{tag}.png", dpi=200)

    fig, ax = plt.subplots(1, nK, figsize=(1.9 * nK + 1, 2.8), sharey=True, constrained_layout=True)
    for k, a in enumerate(np.atleast_1d(ax)):
        bot = np.zeros(len(grid))
        for z in range(1, args.cap + 1):
            a.bar(range(len(grid)), sizes[k, :, z], bottom=bot, width=.9, label=f"{z}",
                  color=plt.cm.Blues(.15 + .8 * (z - 1) / (args.cap - 1)))
            bot += sizes[k, :, z]
        a.set_xticks(range(0, len(grid), 5), [f"{g:g}" for g in grid[::5]])
        a.set_title(f"k = {fac_lab[k]}", loc="left")
        a.set_xlabel("δ")
    np.atleast_1d(ax)[0].set_ylabel("share of plants")
    np.atleast_1d(ax)[-1].legend(title="size", frameon=False, bbox_to_anchor=(1, 1))
    fig.savefig(fig_dir / f"sizes_{tag}.png", dpi=200)

    fig, ax = plt.subplots(figsize=(5.5, 2.6), constrained_layout=True)
    im = heat(ax, empty.mean(0), list(enumerate(f"{g:g}" for g in grid)), "half-spread δ", "Empty core")
    ax.set_yticks(range(nK), fac_lab)
    ax.set_ylabel("coordination cost k")
    fig.colorbar(im, ax=ax, label="share of seeds")
    fig.savefig(fig_dir / f"core_{tag}.png", dpi=200)

    for key in ("seeds", "verdict", "blocks", "window", "n_milp", "n_nonoptimal", "max_mip_gap",
                "W_increase_violations", "Q_increases", "Q_increase_max_rel", "core_gap_over_W_max",
                "eps_max", "share_plants_in_cap_coalitions"):
        print(key, summary[key])


if __name__ == "__main__":
    main()
