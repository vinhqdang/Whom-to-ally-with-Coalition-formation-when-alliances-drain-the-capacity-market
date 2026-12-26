"""Apply the go/no-go rule (protocol section 4) to raw seed files.

Usage: python experiments/analyse.py --config base --cap 4
Reads results/raw/<config>_cap<cap>/seed_*.json (final files only) and writes
results/summary_<config>_cap<cap>.json and figures in results/figures/.
Every number comes from the raw files.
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

from ally.equilibrium import F, find_blocks, gap_bounds  # noqa: E402

THR = 0.01
NK, NPHI = 2, 4


def load(raw_dir: Path) -> list[dict]:
    out = []
    for p in sorted(raw_dir.glob("seed_*.json")):
        out.append(json.loads(p.read_text()))
    return out


def seed_arrays(raw: dict):
    cfg = raw["config"]
    grid = np.asarray(raw["grid"], float)
    nK = len(raw["kappas"])
    W = np.zeros((nK, len(grid)))
    Q = np.zeros((nK, len(grid)))
    core_empty = np.zeros((nK, len(grid)), bool)
    for rec in raw["records"]:
        ki = rec["kappa_index"]
        di = int(np.argmin(np.abs(grid - rec["delta"])))
        W[ki, di] = rec["W"]
        Q[ki, di] = rec["Q"]
        core_empty[ki, di] = not rec["core_nonempty"]
    ctrl_d = np.asarray(raw["control"]["deltas"], float)
    ctrl_W = np.asarray(raw["control"]["W"], float)
    ctrl_Q = np.asarray(raw["control"]["Q"], float)
    return dict(grid=grid, W=W, Q=Q, core_empty=core_empty, ctrl_d=ctrl_d, ctrl_W=ctrl_W,
                ctrl_Q=ctrl_Q, c0=cfg["c0"], dmax=cfg["dmax"], phi_scale=raw["phi_scale"],
                kappas=np.asarray(raw["kappas"]), factors=raw["kappa_factors"],
                sizes=[rec["sizes"] for rec in raw["records"]],
                records=raw["records"], cap=raw["cap"], stats=raw["stats"],
                timing=raw["timing"])


def cell_classes(arr: dict, phis: np.ndarray):
    """Per (kappa, phi) classification for one seed."""
    nK, nP = len(arr["kappas"]), len(phis)
    multiple = np.zeros((nK, nP), bool)
    attrib = np.zeros((nK, nP), bool)
    attrib_weak = np.zeros((nK, nP), bool)
    indet = np.zeros((nK, nP), bool)
    ctrl_mult = np.zeros((nK, nP), bool)
    ctrl_lb = np.zeros((nK, nP))
    ctrl_ub = np.zeros((nK, nP))
    treat_lb = np.zeros((nK, nP))
    treat_ub = np.zeros((nK, nP))
    for pi, phi in enumerate(phis):
        ctrl = gap_bounds(arr["ctrl_d"], arr["ctrl_W"], arr["ctrl_Q"], phi, arr["c0"], arr["dmax"])
        ctrl_lb[:, pi] = ctrl["gapLB"]
        ctrl_ub[:, pi] = ctrl["gapUB"]
        ctrl_mult[:, pi] = ctrl["gapLB"] >= THR
        for ki in range(nK):
            tr = gap_bounds(arr["grid"], arr["W"][ki], arr["Q"][ki], phi, arr["c0"], arr["dmax"])
            treat_lb[ki, pi], treat_ub[ki, pi] = tr["gapLB"], tr["gapUB"]
            m = tr["gapLB"] >= THR
            multiple[ki, pi] = m
            attrib[ki, pi] = m and ctrl["gapUB"] < THR
            attrib_weak[ki, pi] = m and ctrl["gapUB"] <= 0.5 * tr["gapLB"]
            indet[ki, pi] = (tr["gapLB"] < THR <= tr["gapUB"])
    return dict(multiple=multiple, attrib=attrib, attrib_weak=attrib_weak, indet=indet,
                ctrl_mult=ctrl_mult, ctrl_lb=ctrl_lb, ctrl_ub=ctrl_ub,
                treat_lb=treat_lb, treat_ub=treat_ub)


def block_verdict(freq: np.ndarray):
    found, best = find_blocks(freq, thr=0.5, nk=NK, nphi=NPHI)
    return bool(found), (None if best is None else list(map(int, best)))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="base")
    ap.add_argument("--cap", type=int, default=4)
    ap.add_argument("--results", default=None, help="results directory (default ROOT/results)")
    args = ap.parse_args()
    tag = f"{args.config}_cap{args.cap}"
    res_dir = Path(args.results) if args.results else ROOT / "results"
    raw_dir = res_dir / "raw" / tag
    fig_dir = res_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    raws = load(raw_dir)
    if not raws:
        raise SystemExit(f"no final seed files in {raw_dir}")
    arrs = [seed_arrays(r) for r in raws]
    seeds = [r["seed"] for r in raws]
    r_vals = np.geomspace(0.005, 1.0, 40)
    nK = len(arrs[0]["kappas"])
    nP = len(r_vals)

    freq = dict(attrib=np.zeros((nK, nP)), multiple=np.zeros((nK, nP)),
                attrib_weak=np.zeros((nK, nP)), attrib_ind_as_mult=np.zeros((nK, nP)),
                ctrl_mult=np.zeros((nK, nP)), indet=np.zeros((nK, nP)))
    per_seed_F = {}
    for s, arr in zip(seeds, arrs):
        phis = r_vals * arr["phi_scale"]
        cc = cell_classes(arr, phis)
        freq["attrib"] += cc["attrib"]
        freq["multiple"] += cc["multiple"]
        freq["attrib_weak"] += cc["attrib_weak"]
        freq["attrib_ind_as_mult"] += (cc["multiple"] | cc["indet"]) & (cc["ctrl_ub"] < THR)
        freq["ctrl_mult"] += cc["ctrl_mult"]
        freq["indet"] += cc["indet"]
    n = len(arrs)
    for k in freq:
        freq[k] = freq[k] / n

    ver_attrib, blk_attrib = block_verdict(freq["attrib"] > 0.5)
    ver_mult, blk_mult = block_verdict(freq["multiple"] > 0.5)
    ver_weak, blk_weak = block_verdict(freq["attrib_weak"] > 0.5)
    ver_ind, blk_ind = block_verdict(freq["attrib_ind_as_mult"] > 0.5)
    verdict = "GO" if ver_attrib else "NO-GO"

    # core emptiness and sizes, pooled over seeds
    core_share = np.mean([a["core_empty"] for a in arrs], axis=0)       # (nK, nD)
    sizes_hist = {}
    cap_share = []
    vol_seed = []
    for arr in arrs:
        for rec in arr["records"]:
            key = (rec["kappa_index"], rec["delta"])
            sizes_hist.setdefault(str(key), []).extend(rec["sizes"])
            if rec["sizes"]:
                cap_share.append(rec["n_cap"] / len(rec["sizes"]))
        vol_seed.append(arr["Q"])
    vol = np.array(vol_seed)  # (seeds, nK, nD)

    summary = dict(
        config=args.config, cap=args.cap, n_seeds=n, seeds=seeds,
        n_seeds_expected=20, verdict=verdict,
        block_attributable=dict(found=ver_attrib, cells=blk_attrib),
        secondary=dict(
            block_multiple_only=dict(found=ver_mult, cells=blk_mult),
            weak_criterion2=dict(found=ver_weak, cells=blk_weak),
            indeterminate_as_multiple=dict(found=ver_ind, cells=blk_ind),
        ),
        kappas=arrs[0]["kappas"].tolist(), kappa_factors=arrs[0]["factors"],
        phi=(r_vals).tolist(),
        freq={k: v.tolist() for k, v in freq.items()},
        core_empty_share_by_kappa_delta=core_share.tolist(),
        grid=arrs[0]["grid"].tolist(),
        coalition_size_counts={k: {str(s): v.count(s) for s in sorted(set(v))}
                               for k, v in sizes_hist.items()},
        share_coalitions_at_cap=(float(np.mean(cap_share)) if cap_share else None),
        mean_Q_by_kappa_delta=vol.mean(axis=0).tolist(),
        mean_control_Q=float(np.mean([a["ctrl_Q"] for a in arrs], axis=0).mean()),
        milp_total=int(sum(a["stats"]["n_milp"] for a in arrs)),
        nonoptimal_total=int(sum(a["stats"]["n_nonoptimal"] for a in arrs)),
        max_gap=float(max(a["stats"]["max_gap"] for a in arrs)),
        wall_time_s_mean=float(np.mean([a["timing"]["wall_time_s"] for a in arrs])),
    )
    out = res_dir / f"summary_{tag}.json"
    out.write_text(json.dumps(summary, indent=1))

    # ----- figures -----------------------------------------------------
    grid = arrs[0]["grid"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, key, title in ((axes[0], "attrib", "attributable share (GO rule)"),
                           (axes[1], "multiple", "multiple share (treatment)")):
        im = ax.imshow(freq[key], aspect="auto", origin="lower", vmin=0, vmax=1, cmap="viridis")
        ax.set_xlabel("phi index (r log-spaced 0.005..1)")
        ax.set_ylabel("kappa factor index")
        ax.set_yticks(range(nK), [str(f) for f in arrs[0]["factors"]])
        ax.set_title(f"{title}, n={n}")
        fig.colorbar(im, ax=ax)
    fig.tight_layout()
    fig.savefig(fig_dir / f"heatmap_{tag}.png", dpi=120)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot(grid, grid, "k--", lw=1, label="45 deg")
    rep_phi = len(r_vals) // 2
    for s, arr in list(zip(seeds, arrs))[:3]:
        phi = r_vals[rep_phi] * arr["phi_scale"]
        for ki in (0, nK // 2, nK - 1):
            Fv = F(arr["Q"][ki], phi, arr["c0"], arr["dmax"])
            ax.plot(grid, Fv, lw=1, label=f"seed {s} kappa {arr['factors'][ki]}")
        Fc = F(np.interp(grid, arr["ctrl_d"], arr["ctrl_Q"]), phi, arr["c0"], arr["dmax"])
        ax.plot(grid, Fc, ":", lw=1.5, label=f"seed {s} control")
    ax.set_xlabel("delta")
    ax.set_ylabel("F(delta)")
    ax.legend(fontsize=6)
    ax.set_title(f"F vs 45 deg, phi index {rep_phi}")
    fig.tight_layout()
    fig.savefig(fig_dir / f"F_curves_{tag}.png", dpi=120)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4))
    mq = vol.mean(axis=0)
    for ki in range(nK):
        ax.plot(grid, mq[ki], label=f"kappa {arrs[0]['factors'][ki]}")
    ax.plot(arrs[0]["ctrl_d"], np.mean([a["ctrl_Q"] for a in arrs], axis=0), "k:", label="control")
    ax.set_xlabel("delta")
    ax.set_ylabel("mean Q (traded volume)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(fig_dir / f"Q_curves_{tag}.png", dpi=120)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4))
    im = ax.imshow(core_share, aspect="auto", origin="lower", vmin=0, vmax=1, cmap="magma")
    ax.set_xlabel("delta index")
    ax.set_ylabel("kappa factor index")
    ax.set_title(f"share of seeds with empty core, n={n}")
    fig.colorbar(im, ax=ax)
    fig.tight_layout()
    fig.savefig(fig_dir / f"core_empty_{tag}.png", dpi=120)
    plt.close(fig)

    sizes_all = {}
    for arr in arrs:
        for rec in arr["records"]:
            for s in rec["sizes"]:
                sizes_all[s] = sizes_all.get(s, 0) + 1
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ks = sorted(sizes_all)
    ax.bar([str(k) for k in ks], [sizes_all[k] for k in ks])
    ax.set_xlabel("coalition size")
    ax.set_ylabel("count over partitions and grid points")
    fig.tight_layout()
    fig.savefig(fig_dir / f"sizes_{tag}.png", dpi=120)
    plt.close(fig)

    print(f"{tag}: n_seeds={n} seeds={seeds}")
    print(f"verdict={verdict} block_attributable={blk_attrib}")
    print(f"secondary: multiple-only={ver_mult} weak-criterion2={ver_weak} "
          f"indeterminate-as-multiple={ver_ind}")
    print(f"summary -> {out}")


if __name__ == "__main__":
    main()
