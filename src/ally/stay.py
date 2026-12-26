"""Stay-or-leave model for one pair of plants (experiments/protocol_v3.md, sections 2-5).

Components
  generate_stay  synthetic instance on a fixed 14-node scenario tree (common random numbers)
  solve_single   exact single-plant subtree MILP; used as a test oracle and for stand-alone plans
  values         exact piecewise-linear value functions V_i(n, s) by backward induction
  cap_function   max{V(n, s), V(n, min(s, c))}, exact, for the CAP arm
  solve_pair     joint MILP for two plants: arms ir, stay, cap, avg, fair
  violation      exact violation of the leaving constraints by a plan
  breakage       violation divided by the larger stand-alone value

Conventions
  Node n has parent PARENT[n] (-1 for the root), period PERIOD[n], probability PROB[n].
  C_i(n) is the expected cost from n on, conditional on reaching n.
  V_i(n, s) is the least such cost when plant i works alone and its stock entering n is s.
  Leaving constraint at non-root n (stay):
      C_i(n) <= V_i(n, s_i(parent)) + delta V_i0 + gamma (V_i0 - C_i(root)).

No approximation of V is used anywhere. Each V_i(n, .) is an exact continuous piecewise-linear
function, linear beyond +-FAR. The stock argument of the leaving constraint is restricted to
the domain [-cum, M_i] of the disaggregated formulation (cum = total demand on the path to the
parent, M_i = largest total path demand, the big-M of production). A stock outside this domain
is not admitted in the MILP. This loses nothing: at the first node where stock exceeds M_i,
production can be cut by the excess e. Every later stock still covers all remaining demand, so
C_i and V_i at later nodes fall by the same holding cost and C_i(root) falls.
"""
from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Optional

import numpy as np
import scipy.sparse as sp
import highspy

T = 6
NN = 14
PARENT = np.array([-1, 0, 1, 1, 2, 3, 4, 4, 5, 5, 6, 7, 8, 9])
PERIOD = np.array([1, 2, 3, 3, 4, 4, 5, 5, 5, 5, 6, 6, 6, 6])
PROB = np.array([1, 1, .5, .5, .5, .5, .25, .25, .25, .25, .25, .25, .25, .25])
CHILD = [[] for _ in range(NN)]
for _n in range(1, NN):
    CHILD[PARENT[_n]].append(_n)
LEAVES = [n for n in range(NN) if not CHILD[n]]
TAU_FRAC = 0.1
FAR = 2.0e4
ARMS = ("ir", "stay", "cap", "avg", "fair")
FAIR_PHI = 0.8
DELTA = 1e-3


@dataclass(frozen=True)
class StayConfig:
    name: str
    N: int = 6
    cv: float = 0.3
    w: float = 5.0
    co: float = 15.0
    v: float = 5.0
    h: float = 1.0
    b: float = 4.0
    bT: float = 50.0
    gammas: tuple = (0.5, 1.0, 2.0, 4.0, 8.0)
    kappa: float = 1.0          # setup multiplier: f = kappa TBO^2 mu / 2


STAY = {
    "stay_k025": StayConfig(name="stay_k025", kappa=0.25),
    "stay_k05": StayConfig(name="stay_k05", kappa=0.5),
    "stay_k1": StayConfig(name="stay_k1", kappa=1.0),
    "stay_k2": StayConfig(name="stay_k2", kappa=2.0),
    "stay_k4": StayConfig(name="stay_k4", kappa=4.0),
}


def bcost(cfg: StayConfig) -> np.ndarray:
    """Backlog cost per unit at each node (b_T in the last period)."""
    return np.where(PERIOD == T, cfg.bT, cfg.b).astype(float)


def subtree(n0: int) -> list:
    out = [n0]
    k = 0
    while k < len(out):
        out.extend(CHILD[out[k]])
        k += 1
    return out


class StayInstance:
    """Parameters for N plants on the common tree.

    d[i, n] demand, tau[i], K[i], f[i] as in protocol section 3.
    M[i] = largest total demand along a root-to-leaf path (big-M for production).
    cum[i, n] = total demand on the path from the root to n, inclusive.
    """

    def __init__(self, cfg, seed, mu, tau, K, f, d):
        self.cfg, self.seed = cfg, seed
        self.N = len(mu)
        self.mu, self.tau, self.K, self.f, self.d = mu, tau, K, f, d
        cum = np.zeros_like(d)
        cum[:, 0] = d[:, 0]
        for n in range(1, NN):
            cum[:, n] = cum[:, PARENT[n]] + d[:, n]
        self.cum = cum
        self.M = cum[:, LEAVES].max(axis=1)


def generate_stay(cfg: StayConfig, seed: int) -> StayInstance:
    """Draw all uniforms and normals first, in a fixed order, then scale by cfg.
    kappa scales only the setup cost f."""
    rng = np.random.default_rng(seed)
    N = cfg.N
    u_mu = rng.random(N)
    u_season = rng.random((N, T))
    eps = rng.standard_normal((N, NN))
    u_cap = rng.random(N)
    u_tbo = rng.random(N)
    mu = 50.0 + 100.0 * u_mu
    season = 0.7 + 0.6 * u_season
    tau = TAU_FRAC * mu
    K = (mu + tau) / (0.8 + 0.3 * u_cap)
    tbo = 1.0 + 2.0 * u_tbo
    f = cfg.kappa * tbo ** 2 * mu / 2.0
    d = np.maximum(0.0, mu[:, None] * season[:, PERIOD - 1] * (1.0 + cfg.cv * eps))
    return StayInstance(cfg, seed, mu, tau, K, f, d)


# ----------------------------------------------------------------------------
# Plans and cost recomputation
# ----------------------------------------------------------------------------
@dataclass
class Plan:
    y: np.ndarray
    x: np.ndarray
    o: np.ndarray
    I: np.ndarray
    B: np.ndarray
    s: np.ndarray
    g: np.ndarray      # hours this plant lends at each node (0 when alone)

    @staticmethod
    def zeros():
        z = np.zeros(NN)
        return Plan(z.copy(), z.copy(), z.copy(), z.copy(), z.copy(), z.copy(), z.copy())


def plan_costs(inst: StayInstance, i: int, plan: Plan):
    """Stage costs cn[n] and conditional expected costs C[n], recomputed from the plan."""
    cfg = inst.cfg
    cn = (inst.f[i] * plan.y + cfg.v * plan.x + cfg.co * plan.o + cfg.h * plan.I
          + bcost(cfg) * plan.B + cfg.w * plan.g)
    C = np.zeros(NN)
    for n in range(NN - 1, -1, -1):
        C[n] = cn[n] + sum(PROB[m] / PROB[n] * C[m] for m in CHILD[n])
    return cn, C


def plan_residual(inst: StayInstance, i: int, plan: Plan, g_in: np.ndarray) -> float:
    """Largest violation of stock balance, split, big-M, capacity, and nonnegativity."""
    worst = 0.0
    for n in range(NN):
        s_par = 0.0 if PARENT[n] < 0 else plan.s[PARENT[n]]
        worst = max(worst, abs(plan.s[n] - (s_par + plan.x[n] - inst.d[i, n])))
        worst = max(worst, abs(plan.I[n] - plan.B[n] - plan.s[n]))
        worst = max(worst, plan.x[n] - inst.M[i] * plan.y[n])
        worst = max(worst, plan.x[n] + inst.tau[i] * plan.y[n] + plan.g[n]
                    - plan.o[n] - g_in[n] - inst.K[i])
        worst = max(worst, -min(plan.x[n], plan.o[n], plan.I[n], plan.B[n], plan.g[n]))
        worst = max(worst, abs(plan.y[n] * (1 - plan.y[n])))
    return float(worst)


# ----------------------------------------------------------------------------
# Exact piecewise-linear functions: (x, y) knots, linear between, FAR at both ends
# ----------------------------------------------------------------------------
def _ev(F, t):
    return np.interp(t, F[0], F[1])


def _simplify(x, y, tol=1e-7):
    """Drop knots that lie on the segment joining their kept neighbour and the next knot."""
    keep = [0]
    for k in range(1, len(x) - 1):
        a = keep[-1]
        yy = y[a] + (y[k + 1] - y[a]) * (x[k] - x[a]) / (x[k + 1] - x[a])
        if abs(yy - y[k]) > tol:
            keep.append(k)
    keep.append(len(x) - 1)
    return x[keep], y[keep]


def _envelope(funcs):
    """Exact lower envelope of PL functions, each given as (lo, hi, (x, y)) and defined on [lo, hi].
    Returns a PL function on [-FAR, FAR]."""
    xs = [np.array([-FAR, FAR])]
    for lo, hi, F in funcs:
        xs.append(F[0][(F[0] >= lo) & (F[0] <= hi)])
        xs.append(np.array([lo, hi]))
    xs = np.unique(np.clip(np.concatenate(xs), -FAR, FAR))
    xs = xs[np.concatenate([[True], np.diff(xs) > 1e-9])]
    L, R = xs[:-1], xs[1:]
    mid = (L + R) / 2
    A = np.full((len(funcs), len(L)), np.inf)
    B = A.copy()
    for i, (lo, hi, F) in enumerate(funcs):
        m = (mid >= lo) & (mid <= hi)
        A[i, m] = _ev(F, L[m])
        B[i, m] = _ev(F, R[m])
    px, py = [], []
    for k in range(len(L)):
        ok = np.isfinite(A[:, k])
        a = A[ok, k]
        b = B[ok, k]
        tie = np.where(a <= a.min() + 1e-7)[0]
        i = tie[np.argmin(b[tie])]
        t = 0.0
        px.append(L[k])
        py.append(a[i])
        while True:
            # first line that crosses below the current one inside the cell
            den = (b - a) - (b[i] - a[i])
            with np.errstate(divide="ignore", invalid="ignore"):
                tc = np.where(den < -1e-12, (a[i] - a) / den, np.inf)
            tc[tc <= t + 1e-12] = np.inf
            j = np.argmin(tc)
            if not tc[j] < 1 - 1e-12:
                break
            cand = np.where(tc <= tc[j] + 1e-12)[0]
            j = cand[np.argmin((b - a)[cand])]
            t = tc[j]
            i = j
            px.append(L[k] + t * (R[k] - L[k]))
            py.append(a[i] + t * (b[i] - a[i]))
    k = len(L) - 1
    ok = np.isfinite(A[:, k])
    px.append(FAR)
    py.append(B[ok, k].min())
    return _simplify(np.array(px), np.array(py))


def _window(H, lo, hi):
    """a -> min over t in [a + lo, a + hi] of H(t), as a PL function of a."""
    x, y = H
    fs = [(-FAR, FAR, (x - lo, y)), (-FAR, FAR, (x - hi, y))]
    for k in range(1, len(x) - 1):
        if y[k] <= y[k - 1] + 1e-12 and y[k] <= y[k + 1] + 1e-12:
            a, b = x[k] - hi, x[k] - lo
            fs.append((a, b, (np.array([a, b]), np.array([y[k], y[k]]))))
    out = []
    for _lo, _hi, (fx, fy) in fs[:2]:
        sl0 = (fy[1] - fy[0]) / (fx[1] - fx[0])
        sl1 = (fy[-1] - fy[-2]) / (fx[-1] - fx[-2])
        ix = fx[1:-1]
        iy = fy[1:-1]
        ex = np.concatenate([[-FAR], ix, [FAR]])
        ey = np.concatenate([[iy[0] + sl0 * (-FAR - ix[0])], iy, [iy[-1] + sl1 * (FAR - ix[-1])]])
        out.append((-FAR, FAR, (ex, ey)))
    return _envelope(out + fs[2:])


def values(inst: StayInstance, i: int):
    """Exact V[n] for plant i alone: V[n] is a PL function of the stock s entering node n."""
    c = inst.cfg
    d = inst.d[i]
    K, tau, f, M = inst.K[i], inst.tau[i], inst.f[i], inst.M[i]
    kap = K - tau
    v, co = c.v, c.co
    assert kap > 0 and M > kap
    V = [None] * NN
    for n in range(NN - 1, -1, -1):
        bn = c.bT if PERIOD[n] == T else c.b
        xs = np.unique(np.concatenate([[-FAR, 0.0, FAR]] + [V[m][0] for m in CHILD[n]]))
        xs = xs[np.concatenate([[True], np.diff(xs) > 1e-9])]
        y = c.h * np.maximum(xs, 0) + bn * np.maximum(-xs, 0)
        for m in CHILD[n]:
            y = y + PROB[m] / PROB[n] * _ev(V[m], xs)
        hc = (xs, y)
        R1 = _window((xs, y + v * xs), 0, kap)
        R2 = _window((xs, y + (v + co) * xs), kap, M)

        def add(R, sl, cst):
            x = np.unique(R[0])
            return (x, _ev(R, x) - sl * x + cst)

        W = _envelope([(-FAR, FAR, hc), (-FAR, FAR, add(R1, v, f)),
                       (-FAR, FAR, add(R2, v + co, f - co * kap))])
        # W is a function of a = s - d[n]; shift to s
        x, yy = W
        sx = np.concatenate([[-FAR], x[1:-1] + d[n], [FAR]])
        wy = yy[1:-1]
        wx = x[1:-1]
        sl0 = (yy[1] - yy[0]) / (x[1] - x[0])
        sl1 = (yy[-1] - yy[-2]) / (x[-1] - x[-2])
        ey = np.concatenate([[wy[0] + sl0 * (-FAR - d[n] - wx[0])], wy,
                             [wy[-1] + sl1 * (FAR - d[n] - wx[-1])]])
        V[n] = _simplify(sx, ey)
    return V


def _pl_max(F, G):
    """Exact pointwise maximum of two PL functions on [-FAR, FAR]."""
    xs = np.unique(np.concatenate([F[0], G[0]]))
    d = _ev(F, xs) - _ev(G, xs)
    cr = []
    for k in np.where(d[:-1] * d[1:] < 0)[0]:
        t = d[k] / (d[k] - d[k + 1])
        cr.append(xs[k] + t * (xs[k + 1] - xs[k]))
    xs2 = np.unique(np.concatenate([xs, cr]))
    h = np.maximum(_ev(F, xs2), _ev(G, xs2))
    return _simplify(xs2, h)


def cap_function(F, c: float):
    """s -> max{V(s), V(min(s, c))} as an exact PL function (the CAP arm's leaving value)."""
    x, y = F
    m = x <= c
    vc = _ev(F, c)
    capped = (np.concatenate([x[m], [c, FAR]]), np.concatenate([y[m], [vc, vc]]))
    return _pl_max(F, capped)


def groups(F, lo: float, hi: float):
    """Maximal concave runs of F on [lo, hi]. Each: (a, b, [(alpha, slope), ...]) with the
    concave run equal to the minimum of its lines alpha + slope * s on [a, b]."""
    x, y = F
    xs = np.concatenate([[lo], x[(x > lo + 1e-7) & (x < hi - 1e-7)], [hi]])
    ys = _ev(F, xs)
    m = np.diff(ys) / np.diff(xs)
    al = ys[:-1] - m * xs[:-1]
    st = [0] + [k for k in range(1, len(m)) if m[k] > m[k - 1] + 1e-7]
    out = []
    for a, b in zip(st, st[1:] + [len(m)]):
        out.append((float(xs[a]), float(xs[b]), [(float(al[k]), float(m[k])) for k in range(a, b)]))
    return out


# ----------------------------------------------------------------------------
# HiGHS helper
# ----------------------------------------------------------------------------
class _Builder:
    def __init__(self):
        self.lb, self.ub, self.cost, self.integ = [], [], [], []
        self.ri, self.rj, self.rv, self.rlo, self.rhi = [], [], [], [], []

    def var(self, lb=0.0, ub=np.inf, cost=0.0, integer=False):
        self.lb.append(lb)
        self.ub.append(ub)
        self.cost.append(cost)
        self.integ.append(integer)
        return len(self.lb) - 1

    def row(self, terms, lo, hi):
        r = len(self.rlo)
        for j, val in terms:
            self.ri.append(r)
            self.rj.append(j)
            self.rv.append(float(val))
        self.rlo.append(lo)
        self.rhi.append(hi)
        return r

    def matrix(self):
        return sp.csc_matrix((np.array(self.rv, float),
                              (np.array(self.ri, int), np.array(self.rj, int))),
                             shape=(len(self.rlo), len(self.lb)))


@dataclass
class _Result:
    status: str
    obj: Optional[float]
    bound: float
    x: Optional[np.ndarray]
    time: float
    gap: float
    nodes: int


def _solve(bld: _Builder, time_limit: float, abs_gap: float, warm=None,
           relax_integrality: bool = False, fix_values=None) -> _Result:
    """Solve with HiGHS. fix_values: (indices, values) pinned by bounds (polish step)."""
    A = bld.matrix()
    ncol, nrow = len(bld.lb), len(bld.rlo)
    lb = np.array(bld.lb, float)
    ub = np.array(bld.ub, float)
    if fix_values is not None:
        idx, val = fix_values
        lb[idx] = val
        ub[idx] = val
    lp = highspy.HighsLp()
    lp.num_col_ = ncol
    lp.num_row_ = nrow
    lp.col_cost_ = np.array(bld.cost, float)
    lp.col_lower_ = lb
    lp.col_upper_ = ub
    lp.row_lower_ = np.array(bld.rlo, float)
    lp.row_upper_ = np.array(bld.rhi, float)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = A.indptr
    lp.a_matrix_.index_ = A.indices
    lp.a_matrix_.value_ = A.data
    integ = [False] * ncol if relax_integrality else bld.integ
    lp.integrality_ = [highspy.HighsVarType.kInteger if t else highspy.HighsVarType.kContinuous
                       for t in integ]
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_abs_gap", float(abs_gap))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_feasibility_tolerance", 1e-9)
    h.setOptionValue("primal_feasibility_tolerance", 1e-9)
    h.passModel(lp)
    if warm is not None:
        sol = highspy.HighsSolution()
        sol.col_value = [float(v) for v in warm]
        sol.value_valid = True
        h.setSolution(sol)
    t0 = time.perf_counter()
    h.run()
    dt = time.perf_counter() - t0
    info = h.getInfo()
    status = h.getModelStatus()
    x = None
    obj = None
    if info.primal_solution_status == 2:
        x = np.asarray(h.getSolution().col_value, dtype=float)
        obj = float(info.objective_function_value)
    return _Result(status=h.modelStatusToString(status), obj=obj,
                   bound=float(info.mip_dual_bound), x=x, time=dt,
                   gap=float(info.mip_gap), nodes=int(info.mip_node_count))


# ----------------------------------------------------------------------------
# Exact single-plant subtree MILP (oracle and stand-alone plans)
# ----------------------------------------------------------------------------
def solve_single(inst: StayInstance, i: int, n0: int = 0, s0: float = 0.0,
                 time_limit: float = 60.0):
    """Least expected cost from node n0 for plant i alone, with stock s0 entering n0.

    Returns (value, Plan). Plan arrays are zero outside the subtree of n0.
    """
    cfg = inst.cfg
    sub = subtree(n0)
    bc = bcost(cfg)
    q = {m: PROB[m] / PROB[n0] for m in sub}
    f, tau, K, M = inst.f[i], inst.tau[i], inst.K[i], inst.M[i]
    b = _Builder()
    Y, X, O, Iv, Bv, S = {}, {}, {}, {}, {}, {}
    for m in sub:
        Y[m] = b.var(0, 1, q[m] * f, True)
        X[m] = b.var(0, np.inf, q[m] * cfg.v)
        O[m] = b.var(0, np.inf, q[m] * cfg.co)
        Iv[m] = b.var(0, np.inf, q[m] * cfg.h)
        Bv[m] = b.var(0, np.inf, q[m] * bc[m])
        S[m] = b.var(-np.inf, np.inf, 0.0)
    for m in sub:
        if m == n0:
            b.row([(S[m], 1), (X[m], -1)], s0 - inst.d[i, m], s0 - inst.d[i, m])
        else:
            b.row([(S[m], 1), (X[m], -1), (S[PARENT[m]], -1)], -inst.d[i, m], -inst.d[i, m])
        b.row([(Iv[m], 1), (Bv[m], -1), (S[m], -1)], 0.0, 0.0)
        b.row([(X[m], 1), (Y[m], -M)], -np.inf, 0.0)
        b.row([(X[m], 1), (Y[m], tau), (O[m], -1)], -np.inf, K)
    res = _solve(b, time_limit, abs_gap=1e-9)
    if res.x is None:
        raise RuntimeError(f"single-plant MILP infeasible: plant {i} node {n0}")
    x = res.x
    plan = Plan.zeros()
    for m in sub:
        plan.y[m] = round(x[Y[m]])
        plan.x[m] = x[X[m]]
        plan.o[m] = x[O[m]]
        plan.I[m] = x[Iv[m]]
        plan.B[m] = x[Bv[m]]
        plan.s[m] = x[S[m]]
    return res.obj, plan


# ----------------------------------------------------------------------------
# Preparation cache
# ----------------------------------------------------------------------------
class Prepared:
    """Per-instance cache: exact value functions, stand-alone plans, IR results."""

    def __init__(self, inst: StayInstance):
        self.inst = inst
        self._V = {}
        self._alone = {}
        self._ir = {}

    def V(self, i: int):
        if i not in self._V:
            self._V[i] = values(self.inst, i)
        return self._V[i]

    def alone(self, i: int):
        """(V_i0, stand-alone plan). V_i0 is the exact value function at (root, 0)."""
        if i not in self._alone:
            _, plan = solve_single(self.inst, i, 0, 0.0)
            self._alone[i] = (float(_ev(self.V(i)[0], 0.0)), plan)
        return self._alone[i]


def _leaving_function(prep: Prepared, i: int, n: int, arm: str):
    F = prep.V(i)[n]
    if arm == "cap":
        s0 = prep.alone(i)[1].s[PARENT[n]]
        return cap_function(F, max(s0, 0.0))
    return F


# ----------------------------------------------------------------------------
# Pair MILP
# ----------------------------------------------------------------------------
def solve_pair(inst: StayInstance, i: int, j: int, arm: str, gamma: Optional[float] = None,
               delta: float = DELTA, abs_gap: Optional[float] = None, time_limit: float = 120.0,
               prep: Optional[Prepared] = None, phi: float = FAIR_PHI) -> dict:
    """Joint MILP for plants (i, j). Objective: minimise C_i(root) + C_j(root).

    Leaving constraint, at each non-root node n of plant p (not for ir):
      C_p(n) + gamma C_p(root) <= V_p(n, s) + delta V_p0 + gamma V_p0,
    with V_p(n, .) written as the concave-group disaggregation (z per group, s_k, h_k).
    arm stay:  V_p(n, .) as is.   arm cap: cap_function.   arm avg: the sum over the nodes
    of each period, weights p.   arm fair: stay plus r_i >= phi r_j, r_j >= phi r_i.
    Warm start: the stand-alone plans (g = 0), feasible for every arm.
    """
    if arm not in ARMS:
        raise ValueError(arm)
    if prep is None:
        prep = Prepared(inst)
    if arm != "ir" and gamma is None:
        raise ValueError("gamma required")
    cfg = inst.cfg
    plants = (i, j)
    K0 = [prep.alone(p)[0] for p in plants]
    if abs_gap is None:
        if arm == "ir":
            abs_gap = 1e-6 * (K0[0] + K0[1])
        else:
            key = ("ir", i, j)
            if key not in prep._ir:
                prep._ir[key] = solve_pair(inst, i, j, "ir", prep=prep)
            s_ir = prep._ir[key]["S_inc"] or 0.0
            abs_gap = max(0.005 * s_ir, 1e-6 * (K0[0] + K0[1]))
    gam = 0.0 if arm == "ir" else float(gamma)
    bc = bcost(cfg)

    b = _Builder()
    V = [dict() for _ in plants]
    for p, pl in enumerate(plants):
        for n in range(NN):
            V[p][n] = dict(
                y=b.var(0, 1, 0.0, True), x=b.var(0, np.inf, 0.0), o=b.var(0, np.inf, 0.0),
                I=b.var(0, np.inf, 0.0), B=b.var(0, np.inf, 0.0),
                s=b.var(-np.inf, np.inf, 0.0), g=b.var(0, np.inf, 0.0),
                C=b.var(0, K0[p] / PROB[n], 1.0 if n == 0 else 0.0))
    for p, pl in enumerate(plants):
        f, tau, K, M = inst.f[pl], inst.tau[pl], inst.K[pl], inst.M[pl]
        o_p = 1 - p
        for n in range(NN):
            vv = V[p][n]
            par = PARENT[n]
            d = inst.d[pl, n]
            if par < 0:
                b.row([(vv["s"], 1), (vv["x"], -1)], -d, -d)
            else:
                b.row([(vv["s"], 1), (vv["x"], -1), (V[p][par]["s"], -1)], -d, -d)
            b.row([(vv["I"], 1), (vv["B"], -1), (vv["s"], -1)], 0.0, 0.0)
            b.row([(vv["x"], 1), (vv["y"], -M)], -np.inf, 0.0)
            b.row([(vv["x"], 1), (vv["y"], tau), (vv["g"], 1), (vv["o"], -1),
                   (V[o_p][n]["g"], -1)], -np.inf, K)
            terms = [(vv["C"], 1.0), (vv["y"], -f), (vv["x"], -cfg.v), (vv["o"], -cfg.co),
                     (vv["I"], -cfg.h), (vv["B"], -bc[n]), (vv["g"], -cfg.w)]
            terms += [(V[p][m]["C"], -PROB[m] / PROB[n]) for m in CHILD[n]]
            b.row(terms, 0.0, 0.0)

    # leaving constraints: disaggregated concave groups, no big-M
    zmap = {}
    H = {}
    for p, pl in enumerate(plants):
        for n in range(1, NN):
            if arm == "ir":
                break
            par = PARENT[n]
            F = _leaving_function(prep, pl, n, arm)
            lo, hi = -float(inst.cum[pl, par]), float(inst.M[pl])
            zmap[(p, n)] = []
            Hk = []
            zs = []
            sks = []
            for a_, b_, lines in groups(F, lo, hi):
                z = b.var(0, 1, 0.0, True)
                sk = b.var(-np.inf, np.inf, 0.0)
                hk = b.var(-np.inf, np.inf, 0.0)
                b.row([(sk, 1), (z, -a_)], 0.0, np.inf)
                b.row([(sk, 1), (z, -b_)], -np.inf, 0.0)
                for al, m in lines:
                    b.row([(hk, 1), (z, -al), (sk, -m)], -np.inf, 0.0)
                zs.append(z)
                sks.append(sk)
                Hk.append(hk)
                zmap[(p, n)].append((a_, b_, z, sk, hk, lines))
            b.row([(z, 1.0) for z in zs], 1.0, 1.0)
            b.row([(k, 1.0) for k in sks] + [(V[p][par]["s"], -1.0)], 0.0, 0.0)
            H[(p, n)] = Hk
    if arm != "ir":
        for p, pl in enumerate(plants):
            agg = {}
            for n in range(1, NN):
                lhs = [(V[p][n]["C"], 1.0), (V[p][0]["C"], gam)] + [(k, -1.0) for k in H[(p, n)]]
                if arm == "avg":
                    agg.setdefault(int(PERIOD[n]), []).append((n, lhs))
                else:
                    b.row(lhs, -np.inf, gam * K0[p] + delta * K0[p])
            if arm == "avg":
                for t, items in agg.items():
                    terms, rhs = [], 0.0
                    for n, lhs in items:
                        w = PROB[n]
                        terms += [(k, v * w) for k, v in lhs]
                        rhs += (gam + delta) * K0[p] * w
                    b.row(terms, -np.inf, rhs)
        if arm == "fair":
            b.row([(V[0][0]["C"], -1.0 / K0[0]), (V[1][0]["C"], phi / K0[1])], phi - 1.0, np.inf)
            b.row([(V[1][0]["C"], -1.0 / K0[1]), (V[0][0]["C"], phi / K0[0])], phi - 1.0, np.inf)

    # warm start from the stand-alone plans (g = 0)
    nc = len(b.lb)
    warm = np.zeros(nc)
    for p, pl in enumerate(plants):
        plan = prep.alone(pl)[1]
        _, Cn = plan_costs(inst, pl, plan)
        for n in range(NN):
            vv = V[p][n]
            warm[vv["y"]] = plan.y[n]
            warm[vv["x"]] = plan.x[n]
            warm[vv["o"]] = plan.o[n]
            warm[vv["I"]] = plan.I[n]
            warm[vv["B"]] = plan.B[n]
            warm[vv["s"]] = plan.s[n]
            warm[vv["g"]] = 0.0
            warm[vv["C"]] = Cn[n]
        if arm == "ir":
            continue
        for n in range(1, NN):
            s_par = plan.s[PARENT[n]]
            best = None
            for a_, b_, z, sk, hk, lines in zmap[(p, n)]:
                if best is None and a_ - 1e-9 <= s_par <= b_ + 1e-9:
                    best = (z, sk, hk, lines)
            for a_, b_, z, sk, hk, lines in zmap[(p, n)]:
                warm[z] = 0.0
                warm[sk] = 0.0
                warm[hk] = 0.0
            z, sk, hk, lines = best
            warm[z] = 1.0
            warm[sk] = s_par
            warm[hk] = min(al + m * s_par for al, m in lines)

    A = b.matrix()
    wv = np.asarray(warm)
    act = A @ wv
    warm_ok = bool(np.all(act >= np.array(b.rlo) - 1e-6) and np.all(act <= np.array(b.rhi) + 1e-6))

    res = _solve(b, time_limit, abs_gap=abs_gap, warm=wv)
    out = dict(arm=arm, gamma=None if arm == "ir" else float(gamma), delta=float(delta),
               V0=K0, abs_gap=float(abs_gap), n_cols=nc, n_rows=len(b.rlo),
               n_binary=int(sum(b.integ)), warm_feasible=warm_ok,
               status=res.status, gap=res.gap, nodes=res.nodes, time=res.time,
               S_inc=None, S_ub=None, C_root=None, plans=None, polished=False)
    out["S_ub"] = float(sum(K0) - res.bound) if np.isfinite(res.bound) else None
    x = res.x
    if x is not None:
        # polish: pin the binaries at their values and re-solve the LP for exact continuous values
        ints = np.nonzero(np.array(b.integ))[0]
        pol = _solve(b, time_limit, abs_gap=0.0, relax_integrality=True,
                     fix_values=(ints, np.round(x[ints])))
        if pol.x is not None:
            x = pol.x
            out["polished"] = True
            out["polish_status"] = pol.status
    if x is not None:
        plans, C_root = [], []
        for p, pl in enumerate(plants):
            vv = V[p]
            plan = Plan(
                y=np.array([round(x[vv[n]["y"]]) for n in range(NN)], float),
                x=np.array([x[vv[n]["x"]] for n in range(NN)]),
                o=np.array([x[vv[n]["o"]] for n in range(NN)]),
                I=np.array([x[vv[n]["I"]] for n in range(NN)]),
                B=np.array([x[vv[n]["B"]] for n in range(NN)]),
                s=np.array([x[vv[n]["s"]] for n in range(NN)]),
                g=np.array([x[vv[n]["g"]] for n in range(NN)]),
            )
            plans.append(plan)
            C_root.append(float(x[vv[0]["C"]]))
        out["S_inc"] = float(sum(K0) - sum(C_root))
        out["C_root"] = C_root
        out["plans"] = plans
        out["C"] = [np.array([x[V[p][n]["C"]] for n in range(NN)]) for p in range(2)]
    return out


def violation(inst: StayInstance, i: int, j: int, plans, gamma: float,
              delta: float = DELTA, prep: Optional[Prepared] = None, rule: str = "stay") -> float:
    """Exact largest violation of the leaving constraints (with the delta and gamma terms),
    over both plants and all non-root nodes, using the exact value functions.

      viol_p(n) = C_p(n) - V_p(n, s_p(parent)) - delta V_p0 - gamma (V_p0 - C_p(root))
    rule "cap": the value is max{V(n,s), V(n, min(s, c))} as in the CAP arm.
    The root contributes C_p(root) - V_p0 (individual rationality). Returns max(0, largest)."""
    if prep is None:
        prep = Prepared(inst)
    worst = -np.inf
    for p, pl in enumerate((i, j)):
        plan = plans[p]
        _, C = plan_costs(inst, pl, plan)
        V0 = prep.alone(pl)[0]
        worst = max(worst, C[0] - V0)
        slack = delta * V0 + gamma * (V0 - C[0])
        for n in range(1, NN):
            F = prep.V(pl)[n]
            if rule == "cap":
                s0 = prep.alone(pl)[1].s[PARENT[n]]
                F = cap_function(F, max(s0, 0.0))
            worst = max(worst, C[n] - _ev(F, plan.s[PARENT[n]]) - slack)
    return float(max(0.0, worst))


def breakage(inst: StayInstance, i: int, j: int, plans, gamma: float, delta: float = DELTA,
             prep: Optional[Prepared] = None) -> float:
    """Largest violation of the leaving constraints (delta and gamma terms included), divided
    by max(V_i0, V_j0) (protocol section 4)."""
    if prep is None:
        prep = Prepared(inst)
    return (violation(inst, i, j, plans, gamma, delta, prep)
            / max(prep.alone(i)[0], prep.alone(j)[0]))


def plan_stats(inst: StayInstance, i: int, j: int, plans) -> dict:
    """Expected average lot size (production per setup) and largest absolute hour debt
    (cumulative net hours lent along a path) for each plant of the pair."""
    out = {}
    for p, pl in enumerate((i, j)):
        plan = plans[p]
        other = plans[1 - p]
        ex = float(np.sum(PROB * plan.x))
        ey = float(np.sum(PROB * plan.y))
        cum = np.zeros(NN)
        for n in range(NN):
            net = plan.g[n] - other.g[n]
            cum[n] = (0.0 if PARENT[n] < 0 else cum[PARENT[n]]) + net
        out[f"lot_{p}"] = ex / ey if ey > 0 else None
        out[f"debt_{p}"] = float(np.max(np.abs(cum)))
    out["debt"] = max(out["debt_0"], out["debt_1"])
    return out
