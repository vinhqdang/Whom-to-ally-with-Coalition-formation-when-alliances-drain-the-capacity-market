"""Coalition-structure equilibrium at one delta and one kappa (protocol 2-4).

w(S) = G(S) - kappa*|S|(|S|-1)/2, G(S) = sum_i V_i - V_S.
Coalitions are priced optimistically until solved: w_opt(S) uses an upper bound
G(S) <= min(sum_i V_i - LB_S, sum_i u_i) with u_i = V_i(d) - V_i(0) (Prop. 3).
The LP and IP over partitions are re-solved until every coalition in the
support is exact. Then the LP and IP values are exact.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog
from scipy.optimize import milp as scipy_milp
from scipy.sparse import csc_matrix

from .oracle import Oracle

EXACT_TOL = 1e-7


def pairs(s: int) -> float:
    return s * (s - 1) / 2.0


def coalitions(N: int, cap: int) -> list:
    out = []
    for s in range(2, min(cap, N) + 1):
        out.extend(combinations(range(N), s))
    return out


def _incidence(cols, N):
    rows, c = [], []
    for j, S in enumerate(cols):
        for i in S:
            rows.append(i)
            c.append(j)
    return csc_matrix((np.ones(len(rows)), (rows, c)), shape=(N, len(cols)))


def partition_record(orc: Oracle, d: float, kappa: float, cap: int | None = None,
                     all_coal=None) -> dict:
    """Exact (lazy) LP/IP over partitions at (d, kappa). Returns a record."""
    inst = orc.inst
    N = inst.N
    cap = orc.cap if cap is None else cap
    d = float(d)
    Vi = np.array([orc.value((i,), d) for i in range(N)])
    Qi = np.array([orc.solve((i,), d)["Q"] for i in range(N)])
    V0 = np.array([orc.value((i,), 0.0) for i in range(N)])
    ui = Vi - V0
    sumV = lambda S: Vi[list(S)].sum()
    sumU = lambda S: ui[list(S)].sum()

    if all_coal is None:
        all_coal = coalitions(N, cap)

    # Prop. 3 screening statistics (independent of the exact solves)
    screened = sum(1 for S in all_coal if sumU(S) <= kappa * pairs(len(S)))

    def w_now(S, w_opt_cache):
        key = (S, d)
        if key in orc.exact:
            return sumV(S) - orc.exact[key]["value"] - kappa * pairs(len(S))
        return w_opt_cache[S]

    # Initial optimistic weights; LP is only computed when the cheap bound is positive
    w_opt = {}
    for S in all_coal:
        cheap_lb = orc.lb(S, d, use_lp=False)
        ub = min(sumV(S) - cheap_lb, sumU(S)) - kappa * pairs(len(S))
        if ub <= EXACT_TOL:
            continue
        lpb = orc.lb(S, d, use_lp=True)
        ub = min(sumV(S) - lpb, sumU(S)) - kappa * pairs(len(S))
        if ub > EXACT_TOL:
            w_opt[S] = ub
    cols = list(w_opt.keys())
    singles = [(i,) for i in range(N)]
    allcols = singles + cols
    n_cand = len(cols)

    def weights(cs):
        return np.array([0.0 if len(S) == 1 else w_now(S, w_opt) for S in cs])

    def lazy(mode):
        while True:
            w = weights(allcols)
            A = _incidence(allcols, N)
            if mode == "lp":
                res = linprog(-w, A_eq=A, b_eq=np.ones(N), bounds=(0, 1), method="highs")
                x = res.x
                val = -res.fun
            else:
                res = scipy_milp(-w, constraints=LinearConstraint(A, 1, 1),
                                 integrality=np.ones(len(allcols)), bounds=Bounds(0, 1),
                                 options=dict(mip_rel_gap=1e-9, time_limit=120))
                x = res.x
                val = -res.fun
            chosen = [allcols[j] for j in np.nonzero(x > 1e-7)[0]]
            pending = [S for S in chosen if len(S) > 1 and (S, d) not in orc.exact]
            if not pending:
                pi = None
                if mode == "lp":
                    pi = (-np.asarray(res.eqlin.marginals)).tolist()  # payoffs, max form
                return float(val), chosen, pi
            for S in pending:
                orc.solve(S, d)

    LP, lp_part, pi = lazy("lp")
    IP, part, _ = lazy("ip")

    # Lower-bound partition cost (W_lo) with bounds in place of exact values
    low_cost = []
    for S in allcols:
        if len(S) == 1:
            low_cost.append(Vi[S[0]])
        else:
            low_cost.append(orc.lb(S, d, use_lp=True) + kappa * pairs(len(S)))
    A = _incidence(allcols, N)
    res = scipy_milp(np.array(low_cost), constraints=LinearConstraint(A, 1, 1),
                     integrality=np.ones(len(allcols)), bounds=Bounds(0, 1),
                     options=dict(mip_rel_gap=1e-9, time_limit=120))
    W_lo = float(res.fun)

    totV = float(Vi.sum())
    W = totV - IP                  # total cost of the best partition
    Qpart = 0.0
    sizes = []
    for S in part:
        if len(S) == 1:
            Qpart += Qi[S[0]]
        else:
            Qpart += orc.solve(S, d)["Q"]
            sizes.append(len(S))
    core_gap = LP - IP
    return dict(
        delta=d, kappa=float(kappa), W=float(W), W_lo=float(W_lo), Q=float(Qpart),
        LP=float(LP), IP=float(IP), core_gap=float(core_gap),
        core_gap_rel=float(core_gap / W) if W > 0 else 0.0,
        core_nonempty=bool(core_gap <= 1e-4 * W),
        eps=float(core_gap / N),
        partition=[list(S) for S in part],
        sizes=sorted(sizes),
        n_cols=int(n_cand),
        n_cap=int(sum(1 for s in sizes if s == cap)),
        prop3_screened_share=float(screened / len(all_coal)) if all_coal else 0.0,
        pi=pi,
        sumV=totV,
    )
