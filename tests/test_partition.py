"""Lazy partition result == brute force over all partitions; core test == full LP."""
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog
from scipy.optimize import milp as scipy_milp

from ally.instance import generate
from ally.oracle import Oracle
from ally.partition import _incidence, coalitions, pairs, partition_record


def set_partitions(items, max_size):
    """All set partitions of items into blocks of size <= max_size."""
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    from itertools import combinations
    for k in range(0, min(max_size - 1, len(rest)) + 1):
        for comb in combinations(rest, k):
            block = (first,) + comb
            remaining = [x for x in rest if x not in comb]
            for p in set_partitions(remaining, max_size):
                yield [block] + p


def brute(orc, d, kappa, cap):
    N = orc.inst.N
    best_gain = -np.inf
    best_part = None
    Vi = np.array([orc.value((i,), d) for i in range(N)])
    for P in set_partitions(list(range(N)), cap):
        gain = 0.0
        for S in P:
            S = tuple(sorted(S))
            if len(S) == 1:
                continue
            gain += Vi[list(S)].sum() - orc.value(S, d) - kappa * pairs(len(S))
        if gain > best_gain + 1e-12:
            best_gain, best_part = gain, P
    return best_gain, best_part


def full_lp_ip(orc, d, kappa, cap):
    N = orc.inst.N
    cols = [tuple(range(i, i + 1)) for i in range(N)] + coalitions(N, cap)
    Vi = np.array([orc.value((i,), d) for i in range(N)])
    w = np.array([0.0 if len(S) == 1 else
                  Vi[list(S)].sum() - orc.value(S, d) - kappa * pairs(len(S)) for S in cols])
    A = _incidence(cols, N)
    lp = linprog(-w, A_eq=A, b_eq=np.ones(N), bounds=(0, 1), method="highs")
    ip = scipy_milp(-w, constraints=LinearConstraint(A, 1, 1), integrality=np.ones(len(cols)),
                    bounds=Bounds(0, 1))
    return -lp.fun, -ip.fun


def test_lazy_equals_brute_force_and_core(tiny5_cfg):
    inst = generate(tiny5_cfg, 1)
    cap = 4
    for d in (0.5, 2.0):
        for kappa_frac in (0.0, 0.05, 0.3):
            orc = Oracle(inst, cap=cap)
            V0 = np.array([orc.value((i,), 0.0) for i in range(inst.N)])
            Vd = np.array([orc.value((i,), 5.0) for i in range(inst.N)])
            kappa = kappa_frac * (Vd - V0).mean()
            rec = partition_record(orc, d, kappa, cap=cap)
            bg, bp = brute(orc, d, kappa, cap)
            Vi = np.array([orc.value((i,), d) for i in range(inst.N)])
            IP_brute = bg
            assert abs(rec["IP"] - IP_brute) <= 1e-6 * max(1.0, abs(IP_brute)) + 1e-6, (d, kappa_frac, rec["IP"], IP_brute)
            assert abs(rec["W"] - (Vi.sum() - IP_brute)) <= 1e-5 * Vi.sum()
            lp_full, ip_full = full_lp_ip(orc, d, kappa, cap)
            assert abs(rec["LP"] - lp_full) <= 1e-6 * max(1.0, abs(lp_full)) + 1e-6
            assert abs(rec["IP"] - ip_full) <= 1e-6 * max(1.0, abs(ip_full)) + 1e-6
            assert rec["core_nonempty"] == (rec["LP"] - rec["IP"] <= 1e-4 * rec["W"])
            assert rec["W_lo"] <= rec["W"] + 1e-6
            assert rec["LP"] >= rec["IP"] - 1e-6


def test_prop5_W_concave_nondecreasing_Q_nonincreasing(tiny_cfg):
    inst = generate(tiny_cfg, 2)
    cap = 4
    orc = Oracle(inst, cap=cap)
    grid = np.linspace(0.5, 5.0, 10)
    kappa = 0.0
    Ws, Qs = [], []
    for d in grid:
        best, bestQ = np.inf, None
        Vi = np.array([orc.value((i,), d) for i in range(inst.N)])
        Qi = np.array([orc.solve((i,), d)["Q"] for i in range(inst.N)])
        for P in set_partitions(list(range(inst.N)), cap):
            cost, Q = 0.0, 0.0
            for S in P:
                S = tuple(sorted(S))
                if len(S) == 1:
                    cost += Vi[S[0]]
                    Q += Qi[S[0]]
                else:
                    cost += orc.value(S, d) + kappa * pairs(len(S))
                    Q += orc.solve(S, d)["Q"]
            if cost < best - 1e-9:
                best, bestQ = cost, Q
        Ws.append(best)
        Qs.append(bestQ)
    Ws, Qs = np.array(Ws), np.array(Qs)
    assert np.all(np.diff(Ws) >= -1e-6), Ws
    assert np.all(np.diff(Ws, 2) <= 1e-6 * Ws.max()), np.diff(Ws, 2)
    assert np.all(np.diff(Qs) <= 1e-6 * max(1.0, Qs.max())), Qs
