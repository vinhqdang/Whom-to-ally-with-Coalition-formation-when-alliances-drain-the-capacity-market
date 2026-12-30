"""Vector PDF figures for the paper, written to paper/fig/, and the numbers for the captions, written to paper/tab/fignumbers.json.
Run from the repository root.  Everything is computed or loaded from results/stable_structure/*.jsonl; every figure asserts the facts it shows.
figure 2 (proof.pdf) is a schematic: its positions are hand-placed, the axes are off and it shows no computed data."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, json, itertools, time, collections
sys.path.insert(0, "experiments/stable_structure")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Polygon
from matplotlib.ticker import FuncFormatter, NullFormatter
from scipy.spatial import ConvexHull
import inventory as V
from inventory import Inst, lp, stable, sweep
import exact as E

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
DARK, GRAY, LGRAY = "#191919", "#666666", "#d9d9d9"
R, OUT, TAB = "results/stable_structure/", "paper/fig/", "paper/tab/fignumbers.json"
plt.rcParams.update({"font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix", "font.size": 9.6,
                     "axes.titlesize": 9.6, "axes.labelsize": 9.6, "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 9,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": DARK, "axes.labelcolor": DARK,
                     "xtick.color": DARK, "ytick.color": DARK, "text.color": DARK, "legend.frameon": False,
                     "pdf.fonttype": 42, "axes.linewidth": 0.6, "lines.linewidth": 1.2})
SAVE = dict(metadata={"CreationDate": None}, bbox_inches="tight", pad_inches=0.03)
NUM = {}
load = lambda p: [json.loads(l) for l in open(R + p)]
EXACT = {tuple(d["key"]): d for d in load("exact.jsonl")}
SETC = {tuple(d["key"]): d for d in load("inventory_small.jsonl") + load("inventory_large.jsonl")}
SET_C = list(SETC.values())


def save(fig, name):
    fig.savefig(OUT + name, **SAVE)
    plt.close(fig)


def instance(n, seed, t, g, f):
    """Inst.random with the coordinates and demand standard deviations it is drawn from (same generator, same order of draws)"""
    I = Inst.random(n, seed, t, g, f)
    r = np.random.default_rng(seed); X = r.random((n, 2)); sd = r.uniform(10, 100, n)
    assert np.allclose(np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)) * t, I.d)
    assert np.allclose(sd ** 2, I.s)
    return I, X, sd


def site_of(I, C):
    """warehouse site of a group: argmin f_j + sum of d_ij"""
    return int(np.argmin(I.f + I.d[list(C)].sum(0)))


def tup(mask, n):
    return tuple(i for i in range(n) if mask >> i & 1)


def group_outline(ax, P, r=0.05, color=BLUE, ls="-", lw=1.2, alpha=1.0, zorder=2):
    """rounded outline around points P: convex hull of circles of radius r"""
    P = np.asarray(P, float); a = np.linspace(0, 2 * np.pi, 32, endpoint=False)
    ring = (P[:, None, :] + r * np.stack([np.cos(a), np.sin(a)], 1)[None]).reshape(-1, 2)
    h = ConvexHull(ring); xy = ring[np.r_[h.vertices, h.vertices[0]]]
    ax.plot(xy[:, 0], xy[:, 1], color=color, ls=ls, lw=lw, alpha=alpha, zorder=zorder)


def spokes(ax, X, j, firms, color=GRAY, lw=0.6):
    for i in firms:
        ax.plot([X[j, 0], X[i, 0]], [X[j, 1], X[i, 1]], color=color, lw=lw, zorder=1)


def firm_dots(ax, P, ms=3.2):
    ax.plot(np.asarray(P)[:, 0], np.asarray(P)[:, 1], "o", ms=ms, mfc=DARK, mec=DARK, ls="none", zorder=5)


def site_square(ax, p, ms=4.0):
    ax.plot(p[0], p[1], "s", ms=ms, mfc=DARK, mec=DARK, zorder=6)


def draw_group(ax, X, C, j, color=GRAY):
    """a group as spokes from its warehouse to its firms; the warehouse is at the location of a firm: open square around the dot"""
    assert j in C
    spokes(ax, X, j, C, color=color); ax.plot(*X[j], "s", ms=6.8, mfc="white", mec=DARK, mew=0.9, zorder=4); firm_dots(ax, X[list(C)])


def unit_map(ax):
    ax.set_xlim(-0.05, 1.05); ax.set_ylim(-0.05, 1.05); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)


# ---------------------------------------------------------------- figure 1
def fig_example():
    """four equal firms at one site: site cost 1, coordination 0.17 per pair; transport and demand terms are zero"""
    g = 0.17
    I = Inst(np.ones(4), np.zeros((4, 1)), [1.0], 0.0, [g * k * (k - 1) / 2 for k in range(5)])
    tot_all, tot_three, tot_pairs = I.c(range(4)), I.c(range(3)), I.c((0, 1)) + I.c((2, 3))
    assert f"{tot_all:.2f}" == "2.02" and f"{tot_all / 4:.3f}" == "0.505"
    assert f"{tot_three:.2f}" == "1.51" and f"{tot_three / 3:.3f}" == "0.503"
    assert f"{tot_pairs:.2f}" == "2.34" and f"{tot_pairs / 4:.3f}" == "0.585"
    assert not stable(I, (0, 1, 2, 3)), "four firms are expected to be unstable"
    assert stable(I, (0, 1, 2)) and stable(I, (0, 1)) and stable(I, (2, 3))
    P = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    panels = [
        ("(a) All four together", [0, 1, 2, 3], [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], [[0, 1, 2, 3]], ORANGE, "--",
         f"total {tot_all:.2f}, {tot_all / 4:.3f} per firm"),
        ("(b) Three firms leave", [0, 1, 2], [(0, 1), (0, 2), (1, 2)], [[0, 1, 2]], BLUE, "-",
         f"total of the three {tot_three:.2f}, {tot_three / 3:.3f} per firm"),
        ("(c) Two pairs", [0, 1, 2, 3], [(0, 1), (2, 3)], [[0, 1], [2, 3]], BLUE, "-",
         f"total {tot_pairs:.2f}, {tot_pairs / 4:.3f} per firm"),
    ]
    fig, axs = plt.subplots(1, 3, figsize=(6.4, 2.2))
    for ax, (title, lit, edges, groups, col, ls, label) in zip(axs, panels):
        for a, b in edges: ax.plot(*P[[a, b]].T, color=GRAY, lw=1.0, zorder=1)
        for grp in groups: group_outline(ax, P[grp], r=0.2, color=col, ls=ls, lw=1.2)
        for i in range(4):
            ax.plot(*P[i], "o", ms=7, mfc=DARK if i in lit else GRAY, mec=DARK if i in lit else GRAY, zorder=4)
        ax.text(0.5, -0.62, label, ha="center", va="center")
        ax.set_xlim(-0.4, 1.4); ax.set_ylim(-0.8, 1.4); ax.set_aspect("equal"); ax.axis("off")
        ax.set_title(title, loc="left")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.02, wspace=0.05)
    save(fig, "example.pdf")


# ---------------------------------------------------------------- figure 2
def fig_proof():
    """schematic of the steps in the proof of Theorem const (theory/price_of_stability.tex); hand-placed positions, axes off, no computed data"""
    J = np.array([0.0, 0.0]); L = np.array([2.9, 0.0])
    U = np.array([[-0.6, 0.45], [0.15, 0.7], [0.65, 0.2], [-0.35, -0.6], [0.45, -0.55], [-0.75, -0.15]])   # near j
    A = np.array([[2.2, 0.75], [2.5, -0.7]])                                                               # far from j
    G = np.array([[-1.0, 1.35], [-0.45, 1.6], [-0.3, 1.2]])                                                # one group removed in (a)
    fig, axs = plt.subplots(1, 3, figsize=(6.4, 2.1))
    for ax, title in zip(axs, ["(a) Remove stable groups", "(b) Split near and far", "(c) Keep and move"]):
        ax.set_xlim(-1.6, 3.6); ax.set_ylim(-1.45, 1.95); ax.set_aspect("equal"); ax.axis("off"); ax.set_title(title, loc="left")
    name = lambda ax, x, y, t: ax.text(x, y, t, ha="center", va="center", zorder=8, bbox=dict(fc="white", ec="none", pad=0.4))
    ax = axs[0]
    spokes(ax, np.vstack([J, U, A, G]), 0, range(1, 12)); firm_dots(ax, np.vstack([U, A, G])); site_square(ax, J); name(ax, 0.05, -0.32, "$j$")
    group_outline(ax, G, r=0.2, color=BLUE)
    ax.annotate("", xy=(0.75, 1.55), xytext=(0.0, 1.45), arrowprops=dict(arrowstyle="-|>", color=DARK, lw=0.8, mutation_scale=8)); ax.text(0.85, 1.55, "removed", ha="left", va="center")
    ax = axs[1]
    ax.add_patch(plt.Circle(J, 1.02, fill=False, ls="--", ec=GRAY, lw=0.8)); firm_dots(ax, np.vstack([U, A])); site_square(ax, J); site_square(ax, L)
    name(ax, 0.05, -0.32, "$j$"); name(ax, 3.2, -0.05, r"$l^{\!*}$"); ax.text(0.0, 1.15, "$U$: near", ha="center", va="bottom"); ax.text(2.35, 1.15, "$A$: far", ha="center", va="bottom")
    ax = axs[2]
    spokes(ax, np.vstack([J, U]), 0, range(1, 7), color=BLUE, lw=0.8); spokes(ax, np.vstack([L, A]), 0, range(1, 3)); firm_dots(ax, np.vstack([U, A])); site_square(ax, J); site_square(ax, L)
    group_outline(ax, U, r=0.2, color=BLUE); name(ax, 0.05, -0.32, "$j$"); name(ax, 3.2, -0.05, r"$l^{\!*}$")
    ax.text(2.4, -1.25, r"repeat for $A$ at $l^{\!*}$", ha="center", va="center")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.02, wspace=0.05)
    save(fig, "proof.pdf")


# ---------------------------------------------------------------- figure 3
def fig_flow():
    """flowchart of the procedure in the section on computing stable partitions (no data)"""
    fig = plt.figure(figsize=(6.4, 3.6)); ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 6.4); ax.set_ylim(0, 3.5); ax.axis("off")
    FS = 9

    def box(cx, cy, w, h, text, fill="white", shape="box"):
        if shape == "box":
            ax.add_patch(FancyBboxPatch((cx - w / 2, cy - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.08", fc=fill, ec=DARK, lw=0.8))
        else:
            ax.add_patch(Polygon([[cx - w / 2, cy], [cx, cy + h / 2], [cx + w / 2, cy], [cx, cy - h / 2]], closed=True, fc=fill, ec=DARK, lw=0.8))
        ax.text(cx, cy, text, ha="center", va="center", fontsize=FS, linespacing=1.25)

    def arr(p, q):
        ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="-|>", color=DARK, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=7))

    W, H = 1.86, 0.84
    c1, c2, c3, row1, row2 = 0.95, 3.12, 5.2, 2.85, 1.55
    box(c1, row1, W, H, "1 Lower bound: column\ngeneration, exact pricing;\ngives $L$ and duals")
    box(c2, row1, W, H, "2 Pool: generated groups,\nbest group of every site and\nsize; integer program gives\na first partition")
    box(c3, row1, W, H, "3 Cheapest partition: integer\nprogram over the pool,\nadd neighbours, repeat")
    box(c3, row2, W, H, "4 Stability test: linear\nprogram for each group")
    box(c2, row2, 1.8, 0.8, "all groups\nstable?", fill="#f2f2f2", shape="diamond")
    box(c1, row2, W, H, "Stable partition with\nproven gap", fill="#f2f2f2")
    box(c2, 0.45, 2.75, 0.7, "5 Forbid unstable groups, and similar groups\nshown unstable by exchange of firms;\nstart from the divided groups")
    arr((c1 + W / 2, row1), (c2 - W / 2, row1))
    arr((c2 + W / 2, row1), (c3 - W / 2, row1))
    arr((c3, row1 - H / 2), (c3, row2 + H / 2))
    arr((c3 - W / 2, row2), (c2 + 0.9, row2))
    arr((c2 - 0.9, row2), (c1 + W / 2, row2))
    ax.text(2.04, row2 + 0.1, "yes", ha="center", va="bottom", fontsize=8.4)
    arr((c2, row2 - 0.4), (c2, 0.45 + 0.35))
    ax.text(c2 + 0.08, 1.0, "no", ha="left", va="center", fontsize=8.4)
    ax.plot([c2 + 1.375, 6.3, 6.3], [0.45, 0.45, row1], color=DARK, lw=0.8, zorder=0)
    arr((6.3, row1), (c3 + W / 2, row1))
    ax.text(5.45, 0.52, "repeat steps 3 and 4", ha="center", va="bottom", fontsize=8.4)
    fig.savefig(OUT + "flow.pdf", **SAVE)
    plt.close(fig)


# ---------------------------------------------------------------- figure 4
def pieces(y, s, k):
    """for one site: the breakpoints theta > 0 of the k smallest values of y + theta*s, and the set of the k smallest on each piece"""
    n = len(y); ev = set()
    for a, b in itertools.combinations(range(n), 2):
        if s[a] != s[b]:
            th = (y[b] - y[a]) / (s[a] - s[b])
            if th > 0: ev.add(float(th))
    ev = np.array([0.0] + sorted(ev))
    mids = np.r_[(ev[:-1] + ev[1:]) / 2, ev[-1] * 2 + 1.0]
    sets = [tuple(sorted(np.argsort(y + t * s, kind="stable")[:k].tolist())) for t in mids]
    return ev, sets


def choose_site():
    """first seed in order, then k=4 before k=3, then first site at which the best group is not the one with the lowest values at theta=0"""
    for seed in range(1, 500):
        I = Inst.random(8, seed, 50., 2., 100.)
        pi = lp(I)["pi"]
        for k in (4, 3):
            for j in range(I.m):
                ev, sets = pieces(I.d[:, j] - pi, I.s, k)
                v = [I.d[list(c), j].sum() - pi[list(c)].sum() + I.K * np.sqrt(I.s[list(c)].sum()) for c in sets]
                if min(v) < v[0] - 1e-6 * abs(v[0]):
                    return seed, I, pi, j, k, ev, sets
    raise RuntimeError("no such site")


def fig_pricing():
    seed, I, pi, j, k, ev, sets = choose_site()
    y, s = I.d[:, j] - pi, I.s
    NUM.update(FpriceSeed=str(seed), FpriceSite=str(j), FpriceK=str(k), FpriceSets=str(len(set(sets))))
    brute = min(I.f[j] + y[list(c)].sum() + I.K * np.sqrt(s[list(c)].sum()) + I.phi[k] for c in itertools.combinations(range(I.n), k))
    a, b = np.triu_indices(I.n, 1); ds = s[a] - s[b]
    with np.errstate(divide="ignore", invalid="ignore"): th = (y[b] - y[a]) / ds
    w = np.flatnonzero(np.isfinite(th) & (th > 0)); w = w[np.argsort(th[w])]
    v, Sw, _ = sweep(y, s, I.f[j], I.K, I.phi, a[w], b[w], th[w])
    assert np.isclose(v[k], brute, rtol=1e-10, atol=1e-10), (v[k], brute)
    val = np.array([I.f[j] + y[list(c)].sum() + I.K * np.sqrt(s[list(c)].sum()) + I.phi[k] for c in sets])
    assert np.isclose(val.min(), brute, rtol=1e-10, atol=1e-10)
    changes = [p for p in range(1, len(sets)) if sets[p] != sets[p - 1]]
    cross = ev[changes]
    x_end = 1.25 * cross.max()
    grid = np.unique(np.r_[ev[ev <= x_end], np.linspace(0, x_end, 500)])
    mid = (grid[:-1] + grid[1:]) / 2
    member = [set(np.argsort(y + t * s, kind="stable")[:k].tolist()) for t in mid]
    fig, (pa, pb) = plt.subplots(1, 2, figsize=(6.4, 2.6), gridspec_kw=dict(wspace=0.3))
    vals_all = np.array([[y[i] + t * s[i] for t in grid] for i in range(I.n)])
    kth = np.sort(vals_all, axis=0)[k]
    for i in range(I.n):
        segs, cols = [], []
        for t in range(len(grid) - 1):
            segs.append([(grid[t], vals_all[i, t]), (grid[t + 1], vals_all[i, t + 1])])
            cols.append(BLUE if i in member[t] else LGRAY)
        pa.add_collection(LineCollection(segs, colors=cols, lw=1.1, zorder=2))
    for c in cross: pa.axvline(c, color=GRAY, ls=":", lw=0.6, zorder=1)
    pa.set_xlim(0, x_end); pa.set_ylim(np.sort(vals_all[:, 0])[1] - 5, kth.max() + 4)      # the lowest line may enter from below
    for q in changes: pa.plot(ev[q], np.sort(y + ev[q] * s)[k - 1], "o", ms=5, mfc="none", mec=DARK, mew=0.8, zorder=6)
    pa.set_xlabel(r"$\theta$"); pa.set_ylabel(r"$d_{ij}-\pi_i+\theta s_i$")
    pa.set_title(f"(a) The {k} lowest values at each $\\theta$", loc="left")
    for kk in ("top", "right"): pa.spines[kk].set_visible(False)
    px = [0.0]; pv = [val[0]]
    for p in range(1, len(sets)):
        if sets[p] != sets[p - 1]: px.append(ev[p]); pv.append(val[p])
    xs = np.r_[px, x_end]; vs = np.r_[pv, pv[-1]]
    pb.plot(xs, vs, drawstyle="steps-post", color=DARK, lw=1.1)
    pm = int(np.argmin(val)); lo_x = ev[pm]
    hi_x = ev[pm + 1] if pm + 1 < len(ev) else x_end
    xm = (lo_x + hi_x) / 2
    pb.plot(xm, brute, "o", ms=4.5, mfc=DARK, mec=DARK, zorder=5)
    pb.annotate(f"best group of {k}", (xm, brute), xytext=(8, 10), textcoords="offset points", ha="left", va="bottom")
    pb.set_xlim(0, x_end); pb.set_xlabel(r"$\theta$"); pb.set_ylabel("reduced cost of the group")
    pb.set_title("(b) Reduced cost of the group chosen at $\\theta$", loc="left")
    for kk in ("top", "right"): pb.spines[kk].set_visible(False)
    for ax in (pa, pb): ax.locator_params(axis="x", nbins=5)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.88, bottom=0.17)
    save(fig, "pricing.pdf")


# ---------------------------------------------------------------- figure 5
def stable_partition(c, F0, A, n):
    """the loop of exact.exact, returning the partition: unstable groups are forbidden and the step repeated"""
    D = c.copy(); P = E.parts(A, n); F = F0
    while True:
        bad = [S for S in P if not E.core(c, F0, S, n)]
        if not bad: return F, P
        D[bad] = np.inf; F, A2 = E.dp(n, D); P = E.parts(A2, n)


def fig_walk():
    n = 14
    I, X, sd = instance(n, 204, 200., 8., 100.)
    c = E.costs(n, I.d, I.f, I.s, I.K, I.phi); F0, A = E.dp(n, c)
    ref = EXACT[(14, 204, 200.0, 8.0, 100.0)]
    P0 = E.parts(A, n)
    assert sorted((bin(m).count("1") for m in P0), reverse=True) == [6, 4, 4] == ref["sizes_cheapest"]
    assert np.isclose(F0[-1], ref["cheapest"], rtol=1e-9)
    Fs, Ps = stable_partition(c, F0, A, n)
    assert np.isclose(Fs[-1] / F0[-1], ref["stable"] / ref["cheapest"], rtol=1e-9)
    assert len(Ps) == 4 and sorted(bin(m).count("1") for m in Ps) == [3, 3, 4, 4]
    lpv = lp(I)["lp"]
    assert np.isclose(lpv, ref["cg_lp"], rtol=1e-9)
    cheap = [tup(m, n) for m in P0]; stab = [tup(m, n) for m in Ps]
    six = [tup(m, n) for m in P0 if bin(m).count("1") == 6][0]
    m6 = sum(1 << i for i in six)
    assert not E.core(c, F0, m6, n)
    split = {}
    assert stable(I, six, split=split) is False
    parts = split[six]
    assert sorted(len(q) for w, q in parts) == [3, 4, 5] and all(np.isclose(w, 0.5, atol=1e-6) for w, q in parts)
    Xdiv = sum(w * I.c(q) for w, q in parts); Ycost = I.c(six)
    assert Xdiv < Ycost
    NUM.update(FwalkL=f"{lpv:.1f}", FwalkCheap=f"{F0[-1]:.1f}", FwalkStable=f"{Fs[-1]:.1f}",
               FwalkPrem=f"{100 * (Fs[-1] / F0[-1] - 1):.2f}", FwalkGroup=f"{Ycost:.1f}", FwalkSplit=f"{Xdiv:.1f}")
    fig, (pa, pb, pc) = plt.subplots(1, 3, figsize=(6.4, 2.6), gridspec_kw=dict(width_ratios=[1, 1.15, 1], wspace=0.12))
    for ax in (pa, pc): unit_map(ax)
    for C in cheap:
        j = site_of(I, C)
        draw_group(pa, X, C, j, color=GRAY)
        if C == six: group_outline(pa, X[list(C)], r=0.05, color=ORANGE, ls="--", lw=1.2)
        else: group_outline(pa, X[list(C)], r=0.05, color=BLUE, lw=1.2)
    cx, cy = X[list(six)].mean(0)
    pa.text(cx + 0.12, X[list(six), 1].min() - 0.07, "empty core", color=DARK, ha="left", va="center", fontsize=9)
    pa.set_title("(a) Cheapest partition", loc="left")
    pa.text(0.5, -0.12, f"cost {F0[-1]:.1f}", transform=pa.transAxes, ha="center", va="top")
    for C in stab:
        j = site_of(I, C)
        draw_group(pc, X, C, j, color=GRAY)
        group_outline(pc, X[list(C)], r=0.05, color=BLUE, lw=1.2)
    pc.set_title("(c) Cheapest stable partition", loc="left")
    pc.text(0.5, -0.12, f"cost {Fs[-1]:.1f}", transform=pc.transAxes, ha="center", va="top")
    zoom = X[list(six)]
    pb.set_xlim(zoom[:, 0].min() - 0.08, zoom[:, 0].max() + 0.08); pb.set_ylim(zoom[:, 1].min() - 0.08, zoom[:, 1].max() + 0.08)
    pb.set_aspect("equal"); pb.set_xticks([]); pb.set_yticks([])
    for s_ in pb.spines.values(): s_.set_visible(False)
    styles = [(BLUE, "-", 0.035), (ORANGE, "--", 0.05), (AQUA, ":", 0.065)]
    handles = []
    for (w, q), (col, ls, r) in zip(parts, styles):
        group_outline(pb, X[list(q)], r=r, color=col, ls=ls, lw=1.3)
        handles.append(Line2D([], [], color=col, ls=ls, lw=1.3, label=f"{len(q)} firms, cost {I.c(q):.1f}"))
    firm_dots(pb, zoom, ms=3.2)
    pb.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.02), fontsize=8.4, handlelength=2.2, labelspacing=0.3)
    pb.text(0.5, -0.46, f"half of the three costs:\n{Xdiv:.1f} < {Ycost:.1f} = cost of the group", transform=pb.transAxes, ha="center", va="top")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.3); fig.canvas.draw()
    ya = pa.get_position().y1; fig.text(pb.get_position().x0, ya + 6 / 72 / fig.get_figheight(), "(b) Why it breaks", ha="left", va="baseline")
    save(fig, "walk.pdf")


# ---------------------------------------------------------------- figure 6
def fig_colgen():
    I, X, sd = instance(40, 0, 50., 2., 100.)
    ref = SETC[(40, 0, 2.0, 100.0)]
    trace = []
    orig_lin, orig_price = V.linprog, V.price

    def lin(*a, **k):
        r = orig_lin(*a, **k)
        trace.append(dict(val=float(r.fun), cols=int(k["A_ub"].shape[1]), lb=-np.inf))
        return r

    def pr(*a, **k):
        out = orig_price(*a, **k)
        q = np.asarray(a[1])
        trace[-1]["lb"] = max(trace[-1]["lb"], float(q.sum() + min(out[0], 0) * a[0].n))
        return out

    V.linprog, V.price = lin, pr
    try:
        r = V.lp(I)
    finally:
        V.linprog, V.price = orig_lin, orig_price
    assert r["exact"] and np.isclose(r["bound"], ref["lp"], rtol=1e-6) and r["rounds"] == ref["rounds"]
    assert len(trace) == r["rounds"] and trace[-1]["cols"] <= len(r["cols"])   # columns added in the last pricing round are not in the last LP solved
    L = r["lp"]
    val = np.array([d["val"] for d in trace]); lbc = np.maximum.accumulate([d["lb"] for d in trace])
    assert np.all(np.isfinite(lbc))
    it = np.arange(1, len(trace) + 1)
    up = 100 * (val / L - 1); lo = 100 * (lbc / L - 1)
    cols = np.array([d["cols"] for d in trace])
    NUM.update(FcgIter=str(r["rounds"]), FcgCols=str(cols[-1]))
    fig, (pa, pb) = plt.subplots(1, 2, figsize=(6.4, 2.5), gridspec_kw=dict(wspace=0.35))
    pa.plot(it, up, color=BLUE, lw=1.3)
    pa.plot(it, lo, color=ORANGE, lw=1.3, ls="--")
    pa.set_yscale("symlog", linthresh=1e-2)
    pa.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}".replace("-", "\u2212")))
    pa.yaxis.set_minor_formatter(NullFormatter())
    pa.set_xlabel("iteration"); pa.set_ylabel("% above $L$ (symmetric log scale)")
    pa.annotate("linear program", (it[-1], up[-1]), xytext=(-6, 7), textcoords="offset points", ha="right", va="bottom")
    pa.annotate("lower bound", (24, lo[23]), xytext=(8, -6), textcoords="offset points", ha="left", va="top")
    pa.set_title("(a) Value by iteration", loc="left")
    pb.plot(it, cols, color=DARK, lw=1.2)
    pb.set_xlabel("iteration"); pb.set_ylabel("groups in the linear program")
    pb.annotate(f"{cols[-1]} groups", (it[-1], cols[-1]), xytext=(0, -9), textcoords="offset points", ha="right", va="top")
    pb.set_title("(b) Size of the linear program", loc="left")
    for ax in (pa, pb):
        ax.set_xlim(0, it[-1] * 1.02)
    fig.subplots_adjust(left=0.1, right=0.99, top=0.9, bottom=0.17)
    save(fig, "colgen.pdf")


# ---------------------------------------------------------------- figure 7
def fig_heat():
    G = collections.defaultdict(list)
    for d in EXACT.values(): G[(d["key"][2], d["key"][3], d["key"][4])].append(d)
    ts, gs, fs = (10., 50., 200.), (0.5, 2., 8., 32.), (0., 100., 400.)
    assert all(len(G[(t, g, f)]) == 10 for t in ts for g in gs for f in fs)
    cnt = {(t, g, f): sum(d["unstable_groups"] > 0 for d in G[(t, g, f)]) for t in ts for g in gs for f in fs}
    tex = [l for l in open("paper/tab/exact.tex") if "&" in l]
    rows = [[x.strip() for x in l.split("\\\\")[0].split("&")] for l in tex]
    for (row, (t, g)) in zip(rows, [(t, g) for t in ts for g in gs]):
        assert float(row[0]) == t and float(row[1]) == g
        assert [int(row[2]), int(row[4]), int(row[6])] == [cnt[(t, g, f)] for f in fs]
    fig, axs = plt.subplots(1, 3, figsize=(6.4, 2.5), gridspec_kw=dict(wspace=0.3))
    cmap = plt.get_cmap("Blues")
    for ax, f, lab in zip(axs, fs, "abc"):
        M = np.array([[cnt[(t, g, f)] for g in gs] for t in ts], float)
        mesh = ax.pcolormesh(np.arange(len(gs) + 1), np.arange(len(ts) + 1), M, cmap=cmap, vmin=0, vmax=10,
                             edgecolors="white", linewidth=1.4)
        for a_ in range(len(ts)):
            for b_ in range(len(gs)):
                v = M[a_, b_]
                ax.text(b_ + .5, a_ + .5, f"{int(v)}", ha="center", va="center", color="white" if v >= 5 else DARK, fontsize=9)
        ax.set_xticks(np.arange(len(gs)) + .5); ax.set_xticklabels([f"{g:g}" for g in gs])
        ax.set_yticks(np.arange(len(ts)) + .5); ax.set_yticklabels([f"{t:g}" for t in ts])
        ax.set_xlabel("coordination cost $g$")
        if lab == "a": ax.set_ylabel("transport cost $t$")
        ax.set_title(f"({lab}) $f$ = {f:g}", loc="left")
        ax.tick_params(length=0)
        for s_ in ax.spines.values(): s_.set_visible(False)
    fig.subplots_adjust(left=0.07, right=0.88, top=0.9, bottom=0.18)
    cb = fig.colorbar(mesh, cax=fig.add_axes([0.91, 0.18, 0.014, 0.72]), ticks=[0, 2, 4, 6, 8, 10])
    cb.set_label("unstable games (of 10)", fontsize=9); cb.outline.set_visible(False)
    save(fig, "heat.pdf")


# ---------------------------------------------------------------- figure 8
def fig_spread():
    rng = np.random.default_rng(8)
    gs = (0.5, 2., 8., 32.)
    fig, ax = plt.subplots(figsize=(5.0, 2.4))
    counts = []
    for i, g in enumerate(gs):
        L = [d for d in EXACT.values() if d["key"][3] == g]
        assert len(L) == 90
        pos = np.array([d["stable"] / d["cheapest"] for d in L])
        hit = pos > 1 + 1e-7
        x = i + rng.uniform(-0.2, 0.2, len(L))
        ax.plot(x[~hit], pos[~hit], "o", ms=3.4, mfc=BLUE, mec=BLUE, alpha=.85, ls="none")
        ax.plot(x[hit], pos[hit], "^", ms=4.2, mfc=ORANGE, mec=ORANGE, ls="none")
        counts.append(int(hit.sum()))
        ax.text(i, 1.085, f"{hit.sum()} of 90", ha="center", va="bottom")
    assert sum(counts) == 36
    ax.set_xticks(range(len(gs))); ax.set_xticklabels([f"{g:g}" for g in gs])
    ax.set_xlim(-.5, len(gs) - .5); ax.set_ylim(0.995, 1.11); ax.set_yticks([1.0, 1.02, 1.04, 1.06, 1.08])
    ax.set_xlabel("coordination cost $g$"); ax.set_ylabel("price of stability")
    ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc=BLUE, mec=BLUE, ms=4, label="equal to 1"),
                       Line2D([], [], marker="^", ls="none", mfc=ORANGE, mec=ORANGE, ms=4.5, label="above 1")],
              loc="center left", bbox_to_anchor=(1.01, 0.5))
    NUM.update(Fgmany=", ".join(map(str, counts)))
    fig.subplots_adjust(left=0.12, right=0.84, top=0.95, bottom=0.17)
    save(fig, "spread.pdf")


# ---------------------------------------------------------------- figure 9
def fig_scale():
    ns = (10, 20, 40, 60, 100)
    rng = np.random.default_rng(9)
    fig, (pa, pb) = plt.subplots(1, 2, figsize=(6.4, 2.5), gridspec_kw=dict(wspace=0.3))
    meds = {}
    for i, n in enumerate(ns):
        L = [d for d in SET_C if d["key"][0] == n]
        tm = np.array([d["time"] for d in L])
        gp = np.array([max(0., 100 * (d["stable"] / d["lp"] - 1)) for d in L])
        for ax, y, key in ((pa, tm, "t"), (pb, gp, "g")):
            x = i + rng.uniform(-.18, .18, len(y))
            ax.plot(x, y, "o", ms=2.4, mfc=LGRAY, mec=GRAY, mew=0.3, ls="none", zorder=1)
            med = float(np.median(y)); meds[(key, n)] = med
            ax.plot([i - .3, i + .3], [med, med], color=DARK, lw=1.5, zorder=3)
            ax.text(i + (.33 if key == "t" else 0), med if key == "t" else -0.045, (f"{med:.0f}" if med >= 10 else f"{med:.1f}") if key == "t" else f"{med:.2f}", va="center", ha="left" if key == "t" else "center", fontsize=8.4)
    assert int(round(meds[("t", 100)])) == 33 and int(round(max(d["time"] for d in SET_C))) == 254
    assert f"{max(max(0., 100 * (d['stable'] / d['lp'] - 1)) for d in SET_C):.2f}" == "0.83"
    for ax in (pa, pb):
        ax.set_xticks(range(len(ns))); ax.set_xticklabels([str(n) for n in ns]); ax.set_xlim(-.6, len(ns) - .25)
        ax.set_xlabel("number of firms")
    pa.set_yscale("log"); pa.set_ylabel("computing time (s)")
    pa.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}")); pa.yaxis.set_minor_formatter(NullFormatter())
    pa.set_title("(a) Computing time", loc="left")
    pb.set_ylabel("gap to the linear bound (%)"); pb.set_ylim(-0.085, None)
    pb.set_title("(b) Gap to the linear bound", loc="left")
    fig.subplots_adjust(left=0.08, right=0.98, top=0.9, bottom=0.15)
    save(fig, "scale.pdf")


# ---------------------------------------------------------------- figure 10
def fig_saving():
    ns = (10, 20, 40, 60, 100)
    fig, axs = plt.subplots(1, 3, figsize=(6.4, 2.3), sharey=True, gridspec_kw=dict(wspace=0.12))
    for ax, g, lab in zip(axs, (0.5, 2., 8.), "abc"):
        ser = {"alone": [], "together": [], "stable": []}
        for n in ns:
            L = [d for d in SET_C if d["key"][0] == n and d["key"][2] == g and d["key"][3] == 100.0]
            for k in ser: ser[k].append(float(np.median([d[k] / n for d in L])))
        xs = np.arange(len(ns))
        ax.plot(xs, ser["alone"], color=GRAY, ls="--", marker="^", ms=3.5, lw=1.0, label="all alone")
        ax.plot(xs, ser["together"], color=ORANGE, ls=":", marker="s", ms=3.2, lw=1.3, label="one group of all")
        ax.plot(xs, ser["stable"], color=BLUE, ls="-", marker="o", ms=3.6, lw=2.0, label="stable groups")
        ax.set_yscale("log"); ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_xticks(xs); ax.set_xticklabels([str(n) for n in ns]); ax.set_xlim(-0.4, len(ns) - 0.2); ax.set_xlabel("number of firms")
        ax.set_title(f"({lab}) $g$ = {g:g}", loc="left")
        if lab == "a":
            ax.set_ylabel("median cost per firm"); ax.legend(loc="upper left", fontsize=8.4)
        if lab == "c":
            for k, col, dy in (("alone", GRAY, 0), ("together", DARK, 0), ("stable", DARK, 0)):
                ax.annotate({"alone": "all alone", "together": "one group of all", "stable": "stable groups"}[k], (xs[-1], ser[k][-1]),
                            xytext=(5, 0), textcoords="offset points", va="center", ha="left", fontsize=8.4)
    allv = np.array([v for ax_ in axs for ln in ax_.get_lines() for v in ln.get_ydata()])
    lo_, hi_ = allv.min() * 0.85, allv.max() * 2.2
    for ax_ in axs:
        ax_.set_ylim(lo_, hi_)
        ax_.set_yticks([t for t in (30, 50, 100, 200, 400) if lo_ <= t <= hi_])
        ax_.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    fig.subplots_adjust(left=0.08, right=0.87, top=0.82, bottom=0.2)
    save(fig, "saving.pdf")


# ---------------------------------------------------------------- figure 11
def fig_map():
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 3.2), gridspec_kw=dict(wspace=0.08))
    counts = []
    for ax, g, lab in zip(axs, (0.5, 8.0), "ab"):
        d = SETC[(100, 0, g, 100.0)]
        I, X, sd = instance(100, 0, 50., g, 100.)
        assert d["key"][2] == g and sorted(sum(d["groups"], [])) == list(range(100))
        counts.append(len(d["groups"]))
        sites = set()
        for C in d["groups"]:
            j = site_of(I, C); sites.add(j)
            spokes(ax, X, j, C, color=BLUE, lw=0.8)
        for j in sites: ax.plot(X[j, 0], X[j, 1], "s", ms=8, mfc="white", mec=DARK, mew=0.9, zorder=4)
        ax.scatter(X[:, 0], X[:, 1], s=0.5 * sd, c=DARK, alpha=.85, lw=0, zorder=5)
        unit_map(ax)
        ax.set_title(f"({lab}) $g$ = {g:g}: {len(d['groups'])} groups", loc="left")
    NUM.update(FmapA=str(counts[0]), FmapB=str(counts[1]))
    fig.subplots_adjust(left=0.01, right=0.99, top=0.92, bottom=0.01)
    save(fig, "map100.pdf")


if __name__ == "__main__":
    t0 = time.time()
    fig_example(); fig_proof(); fig_flow(); fig_pricing(); fig_walk(); fig_colgen(); fig_heat(); fig_spread(); fig_scale(); fig_saving(); fig_map()
    json.dump(NUM, open(TAB, "w"), indent=1, ensure_ascii=False)
    print(json.dumps(NUM, indent=1, ensure_ascii=False))
    print("runtime seconds %.1f" % (time.time() - t0))
