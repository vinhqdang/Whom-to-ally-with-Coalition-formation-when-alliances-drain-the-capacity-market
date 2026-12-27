"""Numerical checks for the pair theory (specification: scratchpad spec_theory.md).

  hard    part B: reduction from PARTITION on a deterministic path, 30 random integer lists
  points  part A: point-evaluation recursion for stand-alone values vs the exact functions
  jump    part C: smallest leaving cost D(t) for a required surplus t, and jumps in D
  summary aggregate the jump checkpoints

Usage (from the repository root):
  python experiments/theory_checks.py hard                 -> results/theory/hard.json
  python experiments/theory_checks.py points               -> results/theory/points.json
  python experiments/theory_checks.py jump --workers 4     -> results/theory/jump/*.json
  python experiments/theory_checks.py summary              -> results/theory/jump_summary.json

Only test seeds 0..4 are used. Tolerances are fixed in the code and are not tuned to any result.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ally import stay as S  # noqa: E402
from ally.stay import CHILD, FAR, NN, PARENT, PERIOD, PROB, STAY  # noqa: E402

OUT = ROOT / "results" / "theory"
INF = np.inf
TEST_SEEDS = (0, 1, 2, 3, 4)
GAMMAS = (0.0, 0.5, 1.0)
VERSIONS = ("k025", "k1", "k4", "nosetup")
KEY = {"k025": "stay_k025", "k1": "stay_k1", "k4": "stay_k4"}
PAIRS = ((0, 1), (2, 3), (4, 5))
JUMP_TOL = 2e-6


# ----------------------------------------------------------------------------
# Generic tree and pair builder (used by parts B and C)
# ----------------------------------------------------------------------------
def stay_tree() -> dict:
    return dict(parent=[int(p) for p in PARENT], child=[list(c) for c in CHILD],
                prob=[float(p) for p in PROB])


def path_tree(T: int) -> dict:
    parent = [-1] + list(range(T - 1))
    child = [[n + 1] if n + 1 < T else [] for n in range(T)]
    return dict(parent=parent, child=child, prob=[1.0] * T)


def stay_plant(inst, prep, i: int) -> dict:
    cfg = inst.cfg
    nn = NN
    return dict(d=np.asarray(inst.d[i], float), f=np.full(nn, float(inst.f[i])),
                v=np.full(nn, float(cfg.v)), co=np.full(nn, float(cfg.co)),
                h=np.full(nn, float(cfg.h)), b=S.bcost(cfg).astype(float),
                w=np.full(nn, float(cfg.w)), tau=float(inst.tau[i]), K=float(inst.K[i]),
                M=float(inst.M[i]), r=1.0, V=prep.V(i), cum=np.asarray(inst.cum[i], float))


def build(tree: dict, plants: list, gamma: float, leaving: bool = True,
          delta_var: bool = False, root_cost: float = 1.0, delta_const: float = 0.0):
    """Joint MILP for two plants. Rows follow solve_pair (stay.py): dynamics, capacity with the
    other plant's lent hours, cost identity, concave-group encoding of the leaving values.

    Leaving constraint at non-root n of plant p:
        C_p(n) + gamma C_p(root) - sum_k hk <= gamma K0_p                  (delta = 0)
        C_p(n) + gamma C_p(root) - sum_k hk - delta K0_p <= gamma K0_p     (delta variable)
    The root contributes only C_p(root) <= K0_p through its bound (individual rationality).
    r is the hours received per hour lent (r = 1 is the convention of solve_pair).
    """
    par, child, prob = tree["parent"], tree["child"], tree["prob"]
    nn = len(par)
    K0 = [float(S._ev(plants[p]["V"][0], 0.0)) for p in range(2)]
    bld = S._Builder()
    dl = bld.var(0.0, INF, 1.0) if delta_var else None
    V = [dict() for _ in range(2)]
    for p in range(2):
        for n in range(nn):
            V[p][n] = dict(
                y=bld.var(0, 1, 0.0, True), x=bld.var(0, INF), o=bld.var(0, INF),
                I=bld.var(0, INF), B=bld.var(0, INF), s=bld.var(-INF, INF), g=bld.var(0, INF),
                C=bld.var(0, K0[p] if n == 0 else INF, root_cost if n == 0 else 0.0))
    for p in range(2):
        q = plants[p]
        qo_idx = 1 - p
        for n in range(nn):
            vv = V[p][n]
            pn = par[n]
            d = q["d"][n]
            if pn < 0:
                bld.row([(vv["s"], 1.0), (vv["x"], -1.0)], -d, -d)
            else:
                bld.row([(vv["s"], 1.0), (vv["x"], -1.0), (V[p][pn]["s"], -1.0)], -d, -d)
            bld.row([(vv["I"], 1.0), (vv["B"], -1.0), (vv["s"], -1.0)], 0.0, 0.0)
            bld.row([(vv["x"], 1.0), (vv["y"], -q["M"])], -INF, 0.0)
            bld.row([(vv["x"], 1.0), (vv["y"], q["tau"]), (vv["g"], 1.0), (vv["o"], -1.0),
                     (V[qo_idx][n]["g"], -q["r"])], -INF, q["K"])
            terms = [(vv["C"], 1.0), (vv["y"], -q["f"][n]), (vv["x"], -q["v"][n]),
                     (vv["o"], -q["co"][n]), (vv["I"], -q["h"][n]), (vv["B"], -q["b"][n]),
                     (vv["g"], -q["w"][n])]
            terms += [(V[p][m]["C"], -prob[m] / prob[n]) for m in child[n]]
            bld.row(terms, 0.0, 0.0)
    if leaving:
        for p in range(2):
            q = plants[p]
            for n in range(1, nn):
                pn = par[n]
                lo, hi = -float(q["cum"][pn]), float(q["M"])
                zs, sks, hks = [], [], []
                for a_, b_, lines in S.groups(q["V"][n], lo, hi):
                    z = bld.var(0, 1, 0.0, True)
                    sk = bld.var(-INF, INF)
                    hk = bld.var(-INF, INF)
                    bld.row([(sk, 1.0), (z, -a_)], 0.0, INF)
                    bld.row([(sk, 1.0), (z, -b_)], -INF, 0.0)
                    for al, m in lines:
                        bld.row([(hk, 1.0), (z, -al), (sk, -m)], -INF, 0.0)
                    zs.append(z)
                    sks.append(sk)
                    hks.append(hk)
                bld.row([(z, 1.0) for z in zs], 1.0, 1.0)
                bld.row([(k, 1.0) for k in sks] + [(V[p][pn]["s"], -1.0)], 0.0, 0.0)
                lhs = [(V[p][n]["C"], 1.0), (V[p][0]["C"], gamma)] + [(k, -1.0) for k in hks]
                if dl is not None:
                    lhs.append((dl, -K0[p]))
                bld.row(lhs, -INF, (gamma + delta_const) * K0[p])
    return bld, V, dl, K0


def extract(x: np.ndarray, V: list, nn: int) -> list:
    keys = ("y", "x", "o", "I", "B", "s", "g", "C")
    return [{k: [float(x[V[p][n][k]]) for n in range(nn)] for k in keys} for p in range(2)]


def _f(v):
    return None if v is None or not np.isfinite(v) else float(v)


# ----------------------------------------------------------------------------
# Part B: reduction from PARTITION
# ----------------------------------------------------------------------------
def path_values(d, f, co, h, b, K, M):
    """generalised copy of stay.values for a path with per-period costs (tau = 0, v = 0, prob 1)."""
    T = len(d)
    assert K > 0 and M > K
    V = [None] * T
    for n in range(T - 1, -1, -1):
        c = n + 1 if n + 1 < T else None
        pts = [np.array([-FAR, 0.0, FAR])]
        if c is not None:
            pts.append(V[c][0])
        xs = np.unique(np.concatenate(pts))
        xs = xs[np.concatenate([[True], np.diff(xs) > 1e-9])]
        y = h[n] * np.maximum(xs, 0.0) + b[n] * np.maximum(-xs, 0.0)
        if c is not None:
            y = y + S._ev(V[c], xs)
        hc = (xs, y)
        R1 = S._window((xs, y), 0.0, K)
        R2 = S._window((xs, y + co[n] * xs), K, M)

        def add(R, sl, cst):
            x = np.unique(R[0])
            return (x, S._ev(R, x) - sl * x + cst)

        W = S._envelope([(-FAR, FAR, hc), (-FAR, FAR, add(R1, 0.0, f[n])),
                         (-FAR, FAR, add(R2, co[n], f[n] - co[n] * K))])
        x, yy = W
        sx = np.concatenate([[-FAR], x[1:-1] + d[n], [FAR]])
        wy = yy[1:-1]
        wx = x[1:-1]
        sl0 = (yy[1] - yy[0]) / (x[1] - x[0])
        sl1 = (yy[-1] - yy[-2]) / (x[-1] - x[-2])
        ey = np.concatenate([[wy[0] + sl0 * (-FAR - d[n] - wx[0])], wy,
                             [wy[-1] + sl1 * (FAR - d[n] - wx[-1])]])
        V[n] = S._simplify(sx, ey)
    return V


def hard_instance(a: list) -> dict:
    m = len(a)
    A = sum(a) // 2
    BIG = 12.0 * A * A                     # amendment B': BIG = 12 A^2
    T = 2 * m + 2
    d = np.zeros((2, T))
    f = np.zeros((2, T))
    co = np.full((2, T), BIG)
    h = np.full((2, T), BIG)
    b = np.zeros((2, T))
    w = np.full((2, T), BIG)
    b[:, 1::2] = BIG                       # second period of each block carries BIG backlog cost
    for j, aj in enumerate(a):
        t1, t2 = 2 * j, 2 * j + 1
        d[1, t1] = 4.0                     # plant 2 demand 4, capacity 3
        f[1, t2] = 2.0 * aj                # plant 2 setup in the second period
        w[0, t1] = float(aj)               # plant 1 lends one hour at cost a_j
    t1, t2 = 2 * m, 2 * m + 1              # favour block
    d[0, t1] = 4.0                         # plant 1 demand 4, capacity 3
    f[0, t2] = float(A)
    w[1, t1] = 0.0                         # plant 2 lends for free
    return dict(a=list(map(int, a)), A=A, BIG=BIG, T=T, d=d, f=f, co=co, h=h, b=b, w=w)


def hard_plants(H: dict) -> list:
    T = H["T"]
    out = []
    for p in range(2):
        d = H["d"][p]
        M = float(d.sum())
        V = path_values(d, H["f"][p], H["co"][p], H["h"][p], H["b"][p], 3.0, M)
        out.append(dict(d=d, f=H["f"][p], v=np.zeros(T), co=H["co"][p], h=H["h"][p],
                        b=H["b"][p], w=H["w"][p], tau=0.0, K=3.0, M=M, r=1.0, V=V,
                        cum=np.cumsum(d)))
    return out


def hard_solve(H: dict, root_only: bool) -> dict:
    tree = path_tree(H["T"])
    plants = hard_plants(H)
    bld, V, _, K0 = build(tree, plants, gamma=0.0, leaving=not root_only, root_cost=1.0)
    res = S._solve(bld, 60.0, abs_gap=1e-9)
    if res.obj is None:
        return dict(S=None, status=res.status, K0=K0, time=res.time)
    return dict(S=float(sum(K0) - res.obj), status=res.status, gap=res.gap, K0=K0,
                time=res.time, nodes=res.nodes)


def subset_claim(a: list) -> tuple:
    m = len(a)
    A = sum(a) // 2
    best = 0
    for mask in range(1 << m):
        sJ = sum(a[j] for j in range(m) if (mask >> j) & 1)
        if sJ <= A and sJ > best:
            best = sJ
    return A + best, best == A, A, best


def run_hard() -> dict:
    rng = np.random.default_rng(1)
    cases = []
    while len(cases) < 30:
        m = int(rng.integers(3, 7))
        a = [int(x) for x in rng.integers(1, 7, size=m)]
        if sum(a) % 2 == 0:
            cases.append(a)
    rows, failed = [], None
    t0 = time.time()
    for idx, a in enumerate(cases):
        H = hard_instance(a)
        claim, part, A, best = subset_claim(a)
        ta = time.time()
        full = hard_solve(H, root_only=False)
        t_full = time.time() - ta
        ta = time.time()
        root = hard_solve(H, root_only=True)
        t_root = time.time() - ta
        tol = 1e-6 * max(1.0, A)
        ok_full = full["S"] is not None and abs(full["S"] - claim) <= tol
        ok_root = root["S"] is not None and abs(root["S"] - claim) <= tol
        row = dict(idx=idx, a=a, A=A, best_subset=best, partition=part, claim=claim,
                   S_all=full["S"], S_root=root["S"], status_all=full["status"],
                   status_root=root["status"], K0=full["K0"], ok_all=ok_full, ok_root=ok_root,
                   time_all=t_full, time_root=t_root)
        rows.append(row)
        print(f"[{idx:2d}] a={a} A={A} claim={claim:.6f} S_all={full['S']} S_root={root['S']} "
              f"partition={part} status={full['status']}/{root['status']} "
              f"t={t_full:.2f}s/{t_root:.2f}s")
        if not (ok_full and ok_root):
            failed = row
            print("CLAIM FAILED on instance:", json.dumps(row, default=float))
            print("Stopping part B as specified. No adjustment is made.")
            break
    matches = sum(1 for r in rows if r["ok_all"] and r["ok_root"])
    errs = [abs(r["S_all"] - r["claim"]) for r in rows if r["S_all"] is not None]
    errs_root = [abs(r["S_root"] - r["claim"]) for r in rows if r["S_root"] is not None]
    res = dict(part="B", n_run=len(rows), matches=matches, n_target=30,
               max_err_all=max(errs) if errs else None,
               max_err_root=max(errs_root) if errs_root else None,
               runtime_total_s=time.time() - t0, failed=failed, rows=rows)
    print(f"Part B: matches {matches} of {len(rows)} run (target 30); "
          f"max |S_all - claim| = {res['max_err_all']}; max |S_root - claim| = {res['max_err_root']}; "
          f"runtime {res['runtime_total_s']:.1f}s")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "hard.json").write_text(json.dumps(res, indent=1, default=float))
    return res


# ----------------------------------------------------------------------------
# Part A: point-evaluation recursion
# ----------------------------------------------------------------------------
class PointEval:
    def __init__(self, inst, i: int):
        cfg = inst.cfg
        self.d = inst.d[i]
        self.kap = float(inst.K[i] - inst.tau[i])
        self.f = float(inst.f[i])
        self.v = float(cfg.v)
        self.co = float(cfg.co)
        self.h = float(cfg.h)
        self.b_arr = S.bcost(cfg)
        self.E, self.P = [], []
        for n in range(NN):
            En = {0.0}
            for c in CHILD[n]:
                for m in S.subtree(c):
                    for k in range(0, int(PERIOD[m] - PERIOD[c]) + 2):
                        En.add(self._D(c, m) - k * self.kap)
            self.E.append(sorted(En))
            Pn = set()
            for m in S.subtree(n):
                for k in range(0, int(PERIOD[m] - PERIOD[n]) + 2):
                    Pn.add(self._D(n, m) - k * self.kap)
            self.P.append(np.array(sorted(Pn)))
        self.memo = {}

    def _D(self, n: int, m: int) -> float:
        tot, u = 0.0, m
        while True:
            tot += float(self.d[u])
            if u == n:
                return tot
            u = int(PARENT[u])

    def hc(self, n: int, t: float) -> float:
        bn = self.b_arr[n]
        val = self.h * max(t, 0.0) + bn * max(-t, 0.0)
        for c in CHILD[n]:
            val += PROB[c] / PROB[n] * self.V(c, t)
        return val

    def V(self, n: int, s: float) -> float:
        key = (n, float(s))
        if key in self.memo:
            return self.memo[key]
        a = s - self.d[n]
        best = self.hc(n, a)
        cands = [a + self.kap] + [e for e in self.E[n] if e > a]
        for t in cands:
            val = self.f + self.v * (t - a) + self.co * max(t - a - self.kap, 0.0) + self.hc(n, t)
            if val < best:
                best = val
        self.memo[key] = best
        return best


def kink_stats(F, lo: float, hi: float, Pn: np.ndarray) -> tuple:
    x, y = F
    dom = (x > lo + 1e-9) & (x < hi - 1e-9) & (np.abs(x) < FAR - 1)
    pieces = int(dom.sum()) + 1
    slopes = np.diff(y) / np.diff(x)
    maxd, nconv = 0.0, 0
    for k in np.where(dom)[0]:
        if k == 0 or k >= len(x) - 1:
            continue
        if slopes[k] - slopes[k - 1] > 1e-6:
            nconv += 1
            maxd = max(maxd, float(np.min(np.abs(x[k] - Pn))))
    return pieces, nconv, maxd


def run_points(seeds, kappas, plant_limit: int | None) -> dict:
    rng = np.random.default_rng(12345)
    t0 = time.time()
    max_err, max_rel, n_chk = 0.0, 0.0, 0
    max_kink, max_pieces, max_P, n_convex = 0.0, 0, 0, 0
    worst = None
    per_seed = []
    for seed in seeds:
        for kap in kappas:
            inst = S.generate_stay(STAY[KEY[kap]], seed)
            plants = range(inst.N) if plant_limit is None else range(min(plant_limit, inst.N))
            for i in plants:
                tp = time.time()
                Vex = S.values(inst, i)
                pe = PointEval(inst, i)
                for n in range(NN):
                    lo = -float(inst.cum[i, PARENT[n]]) if PARENT[n] >= 0 else 0.0
                    hi = float(inst.M[i])
                    max_P = max(max_P, len(pe.P[n]))
                    pc, nc, md = kink_stats(Vex[n], lo, hi, pe.P[n])
                    max_pieces = max(max_pieces, pc)
                    n_convex += nc
                    if md > max_kink:
                        max_kink = md
                    for s in rng.uniform(lo, hi, 20):
                        ex = float(S._ev(Vex[n], float(s)))
                        ap = pe.V(n, float(s))
                        err = abs(ap - ex)
                        n_chk += 1
                        if err > max_err:
                            max_err = err
                            worst = dict(seed=seed, kappa=kap, plant=i, node=n, s=float(s),
                                         point=ap, exact=ex)
                        max_rel = max(max_rel, err / max(1.0, abs(ex)))
                per_seed.append(dict(seed=seed, kappa=kap, plant=i,
                                     seconds=time.time() - tp))
                print(f"seed {seed} kap {kap} plant {i}: max err so far {max_err:.3e}, "
                      f"kinks so far {n_convex}, {per_seed[-1]['seconds']:.1f}s", flush=True)
    res = dict(part="A", n_checks=n_chk, max_abs_err=max_err, max_rel_err=max_rel,
               worst=worst, convex_kinks=n_convex, max_kink_distance=max_kink,
               max_pieces=max_pieces, max_size_P=max_P, runtime_s=time.time() - t0,
               per_plant=per_seed)
    print(f"Part A: checks {n_chk}, max abs err {max_err:.3e}, max rel err {max_rel:.3e}, "
          f"convex kinks {n_convex}, max kink distance to P(n) {max_kink:.3e}, "
          f"max pieces {max_pieces}, max |P(n)| {max_P}, runtime {res['runtime_s']:.1f}s")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "points.json").write_text(json.dumps(res, indent=1, default=float))
    return res


# ----------------------------------------------------------------------------
# Part C: smallest leaving cost for a given surplus
# ----------------------------------------------------------------------------
def make_instance(version: str, seed: int):
    if version == "nosetup":
        base = S.generate_stay(STAY["stay_k1"], seed)
        inst = S.StayInstance(base.cfg, seed, base.mu, np.zeros_like(base.tau), base.K,
                              np.zeros_like(base.f), base.d)
        kap = inst.K - inst.tau
        bad = inst.M <= kap
        if bad.any():
            inst.M = np.where(bad, 1.01 * kap, inst.M)
        return inst, int(bad.sum())
    return S.generate_stay(STAY[KEY[version]], seed), 0


def min_delta(tree, plants, gamma, t_req, abs_gap, time_limit=60.0, keep=False):
    bld, V, dl, K0 = build(tree, plants, gamma=gamma, leaving=True, delta_var=True,
                           root_cost=0.0)
    bld.row([(V[0][0]["C"], 1.0), (V[1][0]["C"], 1.0)], -INF, sum(K0) - t_req)
    res = S._solve(bld, time_limit, abs_gap=abs_gap)
    out = dict(D=_f(res.obj), bound=_f(res.bound), status=res.status, gap=_f(res.gap),
               time=res.time, nodes=res.nodes)
    if keep and res.x is not None:
        out["plans"] = extract(res.x, V, NN)
        out["D_check"] = float(res.x[dl])
    return out


def find_runs(ts, Ds, tol=JUMP_TOL):
    runs, k, n = [], 0, len(Ds)
    while k < n:
        l = k
        while l + 1 < n and Ds[l + 1] is not None and Ds[k] is not None and abs(Ds[l + 1] - Ds[k]) <= tol:
            l += 1
        if l > k and Ds[k] is not None and Ds[k] > tol:
            runs.append(dict(k=k, l=l, D=Ds[k], t_lo=ts[k], t_hi=ts[l], span=ts[l] - ts[k]))
        k = l + 1
    return runs


def jump_task(job):
    version, seed, (i, j) = job
    path = OUT / "jump" / f"{version}_s{seed}_p{i}{j}.json"
    if path.exists():
        return str(path)
    t0 = time.time()
    inst, n_fix = make_instance(version, seed)
    prep = S.Prepared(inst)
    tree = stay_tree()
    plants = [stay_plant(inst, prep, i), stay_plant(inst, prep, j)]
    sumV0 = prep.alone(i)[0] + prep.alone(j)[0]
    ir = S.solve_pair(inst, i, j, "ir", prep=prep, abs_gap=1e-7, time_limit=60.0)
    S_IR = ir["S_inc"]
    rec = dict(version=version, seed=seed, pair=[i, j], M_replaced=n_fix, sumV0=float(sumV0),
               S_IR=S_IR, ir_status=ir["status"], ir_gap=_f(ir["gap"]),
               skipped=bool(S_IR is None or S_IR < 1e-3 * sumV0), gammas={})
    if not rec["skipped"]:
        ts = [S_IR * k / 10 for k in range(1, 10)] + [S_IR * (1 - 1e-4)]
        for gamma in GAMMAS:
            grid = [min_delta(tree, plants, gamma, t, abs_gap=1e-7) for t in ts]
            Ds = [g["D"] for g in grid]
            runs = find_runs(ts, Ds)
            entry = dict(t=ts, D=Ds, status=[g["status"] for g in grid],
                         gap=[g["gap"] for g in grid], bound=[g["bound"] for g in grid],
                         time=[g["time"] for g in grid], runs=runs, refine=[])
            if version == "nosetup":
                for r in runs:
                    extra = np.linspace(ts[r["k"]], ts[r["l"]], 7)[1:-1]
                    for t in extra:
                        g = min_delta(tree, plants, gamma, float(t), abs_gap=1e-9, keep=True)
                        Vk = [[prep.V(p)[n] for n in range(NN)] for p in (i, j)]
                        entry["refine"].append(dict(
                            t=float(t), D=g["D"], bound=g["bound"], status=g["status"],
                            gap=g["gap"], plants=g.get("plans"),
                            inst=dict(d=[list(map(float, plants[p]["d"])) for p in range(2)],
                                      K=[plants[p]["K"] for p in range(2)],
                                      f=[float(inst.f[q]) for q in (i, j)],
                                      M=[plants[p]["M"] for p in range(2)],
                                      V=[[[list(map(float, x_)), list(map(float, y_))]
                                          for (x_, y_) in Vk[p]] for p in range(2)])))
            rec["gammas"][str(gamma)] = entry
    rec["seconds"] = time.time() - t0
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(rec, default=float))
    n_runs = {g: len(e["runs"]) for g, e in rec["gammas"].items()}
    return f"{path.name} S_IR={S_IR} skipped={rec['skipped']} runs={n_runs} {rec['seconds']:.1f}s"


def run_jump(seeds, versions, workers):
    for s in seeds:
        assert 0 <= s < 200, "only test seeds below 200 are allowed"
    jobs = [(v, s, p) for v in versions for s in seeds for p in PAIRS]
    t0 = time.time()
    if workers <= 1:
        msgs = [jump_task(j) for j in jobs]
    else:
        with Pool(workers) as pool:
            msgs = list(pool.imap_unordered(jump_task, jobs))
    for m in msgs:
        print(m, flush=True)
    print(f"jump: {len(jobs)} tasks in {time.time() - t0:.1f}s")


def summarize() -> dict:
    recs = [json.loads(p.read_text()) for p in sorted((OUT / "jump").glob("*.json"))]
    out = {}
    for version in VERSIONS:
        for gamma in GAMMAS:
            g = str(gamma)
            rs = [r for r in recs if r["version"] == version]
            used = [r for r in rs if not r["skipped"] and g in r["gammas"]]
            skipped = [r for r in rs if r["skipped"]]
            if not used:
                out[f"{version}_g{g}"] = dict(n_pairs=0, n_skipped=len(skipped))
                continue
            big, largest, D50, D100, n_nonopt, d10pos, n_nodual = 0, 0.0, [], [], 0, 0, 0
            jumps = []
            for r in used:
                e = r["gammas"][g]
                n_nonopt += sum(1 for st in e["status"] if st != "Optimal")
                best = max([run["span"] / r["S_IR"] for run in e["runs"]] or [0.0])
                if best >= 0.2 - 1e-12:
                    big += 1
                largest = max(largest, best)
                if e["runs"]:
                    jumps.append(dict(seed=r["seed"], pair=r["pair"], runs=e["runs"]))
                if e["D"][0] is not None and e["D"][0] > JUMP_TOL:
                    d10pos += 1
                if e["D"][4] is None or e["D"][9] is None:
                    n_nodual += 1
                if e["D"][4] is not None:
                    D50.append(e["D"][4])
                if e["D"][9] is not None:
                    D100.append(e["D"][9])
            out[f"{version}_g{g}"] = dict(
                n_pairs=len(used), n_skipped=len(skipped), share_jump20=big / len(used),
                n_pairs_with_jump=len(jumps), share_D10_positive=d10pos / len(used), largest_jump_frac_S_IR=largest,
                median_D50=float(np.median(D50)) if D50 else None,
                median_D100=float(np.median(D100)) if D100 else None,
                n_non_optimal_solves=n_nonopt, n_grid_points_missing_D=n_nodual, jumps=jumps)
    (OUT / "jump_summary.json").write_text(json.dumps(out, indent=1, default=float))
    for k, v in out.items():
        print(k, {kk: vv for kk, vv in v.items() if kk != "jumps"})
    return out


# ----------------------------------------------------------------------------
# Check D: deadzone example on a 4-period path
# ----------------------------------------------------------------------------
def deadzone_plants(H: float, sigma: float = 10.0, w: float = 4.0) -> list:
    T = 4
    K = 3.0
    d = np.zeros((2, T))
    d[1, 0] = 4.0                      # plant 2: demand 4 in period 1
    d[0, 2] = 4.0                      # plant 1: demand 4 in period 3
    f = np.zeros((2, T))
    f[1, 1] = sigma                    # f[2, period 2]
    f[0, 3] = sigma                    # f[1, period 4]
    b = np.full((2, T), H)
    b[1, 0] = 0.0                      # b[2, period 1]
    b[0, 2] = 0.0                      # b[1, period 3]
    co = np.full((2, T), H)
    h = np.full((2, T), H)
    wv = np.full((2, T), H)
    wv[0, 0] = w                       # plant 1 lends in period 1
    wv[1, 2] = w                       # plant 2 lends in period 3
    plants = []
    for p in range(2):
        V = path_values(d[p], f[p], co[p], h[p], b[p], K, float(d[p].sum()))
        plants.append(dict(d=d[p], f=f[p], v=np.zeros(T), co=co[p], h=h[p], b=b[p], w=wv[p],
                           tau=0.0, K=K, M=float(d[p].sum()), r=1.0, V=V, cum=np.cumsum(d[p])))
    return plants


def deadzone_S(H: float, delta: float) -> tuple:
    tree = path_tree(4)
    plants = deadzone_plants(H)
    bld, V, _, K0 = build(tree, plants, gamma=0.0, leaving=True, root_cost=1.0,
                          delta_const=delta)
    res = S._solve(bld, 60.0, abs_gap=1e-9)
    if res.obj is None:
        return None, res.status
    return float(sum(K0) - res.obj), res.status


def run_deadzone() -> dict:
    sigma, w = 10.0, 4.0
    t0 = time.time()
    S_IR_claim = 2 * (sigma - w)
    out = dict(part="D", claim_S_IR=S_IR_claim, cases=[], failures=[])
    for H in (100.0, 1000.0):
        T1 = (1 - 2 * sigma / H) * w / sigma
        T2 = w / sigma
        deltas = sorted(set([round(x, 6) for x in np.arange(0.0, 0.6001, 0.05)]
                            + [T1 - 1e-6, T1 + 1e-6, T2 - 1e-6, T2 + 1e-6]))
        ir, st_ir = deadzone_S(H, 1e9)          # huge delta: leaving constraints slack
        print(f"H={H:g}: S_IR (delta large) = {ir} status {st_ir}; T1={T1:.6f}, T2={T2:.6f}")
        for dl in deltas:
            S_val, st = deadzone_S(H, dl)
            if dl < T1 - 1e-9:
                claim, kind = 0.0, "S=0"
            elif dl >= T2 - 1e-9 and dl >= T2:
                claim, kind = S_IR_claim, "S=S_IR"
            else:
                claim, kind = None, "unclaimed"
            ok = None
            if claim is not None and S_val is not None:
                ok = abs(S_val - claim) <= 1e-6
            row = dict(H=H, delta=dl, S=S_val, status=st, claim=claim, kind=kind, ok=ok)
            out["cases"].append(row)
            print(f"  H={H:g} delta={dl:.6f} S={S_val} [{st}] claim={kind}:{claim} ok={ok}")
            if ok is False:
                out["failures"].append(row)
    out["runtime_s"] = time.time() - t0
    out["n_failures"] = len(out["failures"])
    print(f"Part D: {len(out['cases'])} evaluations, failures {out['n_failures']}, "
          f"runtime {out['runtime_s']:.1f}s")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "deadzone.json").write_text(json.dumps(out, indent=1, default=float))
    return out


# ----------------------------------------------------------------------------
# Check E: linear mixing bound for the no-setup version
# ----------------------------------------------------------------------------
def _slope_at(F, s0: float, s: float) -> float:
    x, y = F
    if s >= s0:
        k = int(np.searchsorted(x, s0, side="right")) - 1
    else:
        k = int(np.searchsorted(x, s0, side="left")) - 1
    k = min(max(k, 0), len(x) - 2)
    return float((y[k + 1] - y[k]) / (x[k + 1] - x[k]))


def run_noset_bound(seeds, gammas=(0.0, 0.5, 1.0)) -> dict:
    lams = [0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0]
    t0 = time.time()
    rows, fails, max_ratio = [], [], 0.0
    for seed in seeds:
        inst, _ = make_instance("nosetup", seed)
        prep = S.Prepared(inst)
        for i, j in PAIRS:
            ir = S.solve_pair(inst, i, j, "ir", prep=prep, abs_gap=1e-7, time_limit=60.0)
            if ir["plans"] is None:
                rows.append(dict(seed=seed, pair=[i, j], error="no IR plan"))
                continue
            pl = (i, j)
            pbar = ir["plans"]
            p0 = [prep.alone(p)[1] for p in pl]
            V0 = [prep.alone(p)[0] for p in pl]
            for gamma in gammas:
                # delta0 from the optimal IR plan, tangent at the stand-alone stock
                delta0 = 0.0
                for pidx, p in enumerate(pl):
                    _, Cbar = S.plan_costs(inst, p, pbar[pidx])
                    for n in range(1, NN):
                        pn = PARENT[n]
                        s0 = float(p0[pidx].s[pn])
                        sbar = float(pbar[pidx].s[pn])
                        Fn = prep.V(p)[n]
                        T_val = float(S._ev(Fn, s0)) + _slope_at(Fn, s0, sbar) * (sbar - s0)
                        val = (Cbar[n] - T_val - gamma * (V0[pidx] - Cbar[0])) / V0[pidx]
                        delta0 = max(delta0, val)
                needed = []
                for lam in lams:
                    worst = 0.0
                    mix = []
                    for pidx, p in enumerate(pl):
                        a0, ab = p0[pidx], pbar[pidx]
                        def mixv(name):
                            return (1 - lam) * getattr(a0, name) + lam * getattr(ab, name)
                        s = mixv("s")
                        plan = S.Plan(y=mixv("y"), x=mixv("x"), o=mixv("o"),
                                      I=np.maximum(s, 0.0), B=np.maximum(-s, 0.0), s=s,
                                      g=mixv("g"))
                        mix.append(plan)
                        _, C = S.plan_costs(inst, p, plan)
                        for n in range(1, NN):
                            sp_ = float(plan.s[PARENT[n]])
                            F = prep.V(p)[n]
                            lhs = (C[n] - float(S._ev(F, sp_)) - gamma * (V0[pidx] - C[0]))
                            worst = max(worst, lhs / V0[pidx])
                    needed.append(max(worst, 0.0))
                bound = [lam * delta0 + 1e-7 for lam in lams]
                bad = [lam for lam, nd, bd in zip(lams, needed, bound) if nd > bd]
                ratios = [nd / (lam * delta0) for lam, nd in zip(lams, needed)
                          if delta0 > 0 and lam * delta0 > 0]
                if ratios:
                    max_ratio = max(max_ratio, max(ratios))
                row = dict(seed=seed, pair=[i, j], gamma=gamma, delta0=delta0,
                           needed=needed, bound=bound, failed_lams=bad)
                rows.append(row)
                if bad:
                    fails.append(row)
                print(f"seed {seed} pair {(i, j)} gamma {gamma}: delta0={delta0:.6g} "
                      f"needed={['%.3g' % x for x in needed]} failed={bad}", flush=True)
    out = dict(part="E", rows=rows, n_failures=len(fails), max_ratio=max_ratio,
               failures=fails, runtime_s=time.time() - t0)
    print(f"Part E: cases {len(rows)}, failures {len(fails)}, largest ratio "
          f"Needed/(lam delta0) = {max_ratio:.4f}, runtime {out['runtime_s']:.1f}s")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "noset_bound.json").write_text(json.dumps(out, indent=1, default=float))
    return out


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("hard")
    pa = sub.add_parser("points")
    pa.add_argument("--seeds", type=int, nargs="+", default=list(TEST_SEEDS))
    pa.add_argument("--kappas", nargs="+", default=["k025", "k1", "k4"])
    pa.add_argument("--plants", type=int, default=None)
    pj = sub.add_parser("jump")
    pj.add_argument("--seeds", type=int, nargs="+", default=list(TEST_SEEDS))
    pj.add_argument("--versions", nargs="+", default=list(VERSIONS))
    pj.add_argument("--workers", type=int, default=4)
    sub.add_parser("summary")
    sub.add_parser("deadzone")
    pe2 = sub.add_parser("noset")
    pe2.add_argument("--seeds", type=int, nargs="+", default=list(TEST_SEEDS))
    a = ap.parse_args()
    if a.cmd == "hard":
        run_hard()
    elif a.cmd == "points":
        run_points(a.seeds, a.kappas, a.plants)
    elif a.cmd == "deadzone":
        run_deadzone()
    elif a.cmd == "noset":
        run_noset_bound(a.seeds)
    elif a.cmd == "jump":
        run_jump(a.seeds, a.versions, min(a.workers, 4))
    else:
        summarize()


if __name__ == "__main__":
    main()
