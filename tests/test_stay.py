"""Stay-or-leave model (exact piecewise-linear V). Seeds 0..2 only.

Checks: exact V against the single-plant MILP oracle; plan costs and balances recomputed
independently; the known k4 cell (seed 0, pair (0,1), gamma 0.5, delta 0) gives S = 0 within
gap; monotonicity in gamma and delta; arm ordering; exact violations; w huge gives S = 0;
kappa changes only f; fairness in fair plans.
"""
import itertools
from dataclasses import replace

import numpy as np

from ally.stay import (NN, STAY, Prepared, breakage, generate_stay, plan_costs,
                       plan_residual, solve_pair, solve_single, violation, _ev)

SEEDS = (0, 1, 2)


def _best_pair(inst, prep):
    best, best_s = None, -1.0
    for i, j in itertools.combinations(range(inst.N), 2):
        r = solve_pair(inst, i, j, "ir", prep=prep, time_limit=60)
        if r["S_inc"] is not None and r["S_inc"] > best_s:
            best, best_s = (i, j), r["S_inc"]
    return best, best_s


def test_exact_value_functions_match_oracle():
    rng = np.random.default_rng(12345)
    for seed in SEEDS:
        inst = generate_stay(STAY["stay_k1"], seed)
        prep = Prepared(inst)
        for i in range(inst.N):
            V = prep.V(i)
            for n in rng.choice(NN, size=6, replace=False):
                for s in rng.uniform(-400.0, 400.0, size=4):
                    ex = solve_single(inst, i, int(n), float(s))[0]
                    dp = float(_ev(V[int(n)], float(s)))
                    assert abs(dp - ex) <= 1e-4 * max(1.0, abs(ex)), (seed, i, n, s, dp, ex)


def test_standalone_costs_and_balances():
    for seed in SEEDS:
        inst = generate_stay(STAY["stay_k1"], seed)
        prep = Prepared(inst)
        for i in range(inst.N):
            val, plan = prep.alone(i)
            _, C = plan_costs(inst, i, plan)
            assert abs(C[0] - val) <= 1e-6 * max(1.0, val)
            assert plan_residual(inst, i, plan, np.zeros(NN)) <= 1e-6


def test_known_cell_k4_seed0_gives_zero_surplus_at_delta_zero():
    inst = generate_stay(STAY["stay_k4"], 0)
    prep = Prepared(inst)
    ir = solve_pair(inst, 0, 1, "ir", prep=prep, time_limit=60)
    gap = 0.005 * ir["S_inc"]
    r = solve_pair(inst, 0, 1, "stay", gamma=0.5, delta=0.0, abs_gap=gap,
                   time_limit=120, prep=prep)
    assert r["status"] == "Optimal", r["status"]
    assert r["S_inc"] <= gap + 1e-6, (r["S_inc"], gap)


def test_monotone_in_gamma_and_delta_and_bounded_by_ir():
    inst = generate_stay(STAY["stay_k1"], 0)
    prep = Prepared(inst)
    (i, j), s_ir = _best_pair(inst, prep)
    assert s_ir > 0
    ir = prep._ir.get(("ir", i, j)) or solve_pair(inst, i, j, "ir", prep=prep)
    tol = 0.005 * s_ir
    prev = -np.inf
    for g in (0.5, 2.0):
        r = solve_pair(inst, i, j, "stay", gamma=g, delta=1e-3, abs_gap=tol,
                       time_limit=120, prep=prep)
        assert r["S_inc"] is not None, r["status"]
        assert r["S_inc"] <= ir["S_ub"] + tol
        assert r["S_inc"] >= prev - tol
        prev = r["S_inc"]
    lo = solve_pair(inst, i, j, "stay", gamma=1.0, delta=0.0, abs_gap=tol, time_limit=120, prep=prep)
    hi = solve_pair(inst, i, j, "stay", gamma=1.0, delta=0.01, abs_gap=tol, time_limit=120, prep=prep)
    assert hi["S_inc"] >= lo["S_inc"] - tol, (lo["S_inc"], hi["S_inc"])


def test_arm_ordering_and_fairness():
    inst = generate_stay(STAY["stay_k1"], 0)
    prep = Prepared(inst)
    (i, j), s_ir = _best_pair(inst, prep)
    tol = 0.005 * s_ir
    kw = dict(gamma=1.0, delta=1e-3, abs_gap=tol, time_limit=120, prep=prep)
    stay = solve_pair(inst, i, j, "stay", **kw)
    cap = solve_pair(inst, i, j, "cap", **kw)
    avg = solve_pair(inst, i, j, "avg", **kw)
    fair = solve_pair(inst, i, j, "fair", **kw)
    for r in (stay, cap, avg, fair):
        assert r["S_inc"] is not None, r["status"]
    assert fair["S_inc"] <= stay["S_inc"] + tol, (fair["S_inc"], stay["S_inc"])
    assert stay["S_inc"] <= s_ir + tol
    assert cap["S_inc"] >= stay["S_inc"] - tol, (cap["S_inc"], stay["S_inc"])
    assert avg["S_inc"] >= stay["S_inc"] - tol, (avg["S_inc"], stay["S_inc"])
    r = [1 - fair["C_root"][p] / prep.alone(pl)[0] for p, pl in enumerate((i, j))]
    assert r[0] >= 0.8 * r[1] - 1e-6 and r[1] >= 0.8 * r[0] - 1e-6, r


def test_exact_violations_small_for_stay_cap_fair_plans():
    inst = generate_stay(STAY["stay_k1"], 0)
    prep = Prepared(inst)
    (i, j), s_ir = _best_pair(inst, prep)
    kw = dict(gamma=1.0, delta=1e-3, abs_gap=0.005 * s_ir, time_limit=120, prep=prep)
    stay = solve_pair(inst, i, j, "stay", **kw)
    cap = solve_pair(inst, i, j, "cap", **kw)
    fair = solve_pair(inst, i, j, "fair", **kw)
    for r, rule in ((stay, "stay"), (cap, "cap"), (fair, "stay")):
        assert r["plans"] is not None, r["status"]
        v = violation(inst, i, j, r["plans"], 1.0, 1e-3, prep, rule=rule)
        assert v <= 1e-3, (rule, v)
        # the stay rule on stay and fair plans: no breakage; more gamma never adds breakage
        if rule == "stay":
            assert breakage(inst, i, j, r["plans"], 1.0, 1e-3, prep) <= 1e-6
        assert (breakage(inst, i, j, r["plans"], 2.0, 1e-3, prep)
                <= breakage(inst, i, j, r["plans"], 0.0, 1e-3, prep) + 1e-12)


def test_plan_costs_match_solver_objective_and_residuals():
    inst = generate_stay(STAY["stay_k1"], 0)
    prep = Prepared(inst)
    (i, j), s_ir = _best_pair(inst, prep)
    r = solve_pair(inst, i, j, "stay", gamma=2.0, delta=1e-3, abs_gap=0.005 * s_ir,
                   time_limit=120, prep=prep)
    assert r["plans"] is not None
    total = 0.0
    for p, pl in enumerate((i, j)):
        assert plan_residual(inst, pl, r["plans"][p], r["plans"][1 - p].g) <= 1e-6
        _, C = plan_costs(inst, pl, r["plans"][p])
        assert abs(C[0] - r["C_root"][p]) <= 1e-6 * max(1.0, C[0])
        total += C[0]
    assert abs((prep.alone(i)[0] + prep.alone(j)[0] - total) - r["S_inc"]) <= 1e-6 * max(1.0, total)


def test_huge_lending_cost_gives_zero_surplus():
    cfg = replace(STAY["stay_k1"], name="stay_wbig", w=1e4)
    inst = generate_stay(cfg, 0)
    prep = Prepared(inst)
    for i, j in [(0, 1), (2, 3)]:
        sumV = prep.alone(i)[0] + prep.alone(j)[0]
        r_ir = solve_pair(inst, i, j, "ir", prep=prep, time_limit=60)
        r_st = solve_pair(inst, i, j, "stay", gamma=1.0, delta=1e-3, time_limit=60, prep=prep)
        assert abs(r_ir["S_inc"]) <= 1e-5 * sumV and r_ir["S_ub"] <= 1e-5 * sumV
        assert abs(r_st["S_inc"]) <= 1e-5 * sumV


def test_kappa_changes_only_setup_cost():
    a = generate_stay(STAY["stay_k1"], 0)
    b = generate_stay(STAY["stay_k2"], 0)
    assert np.array_equal(a.mu, b.mu) and np.array_equal(a.d, b.d)
    assert np.array_equal(a.tau, b.tau) and np.array_equal(a.K, b.K)
    assert np.allclose(b.f, 2.0 * a.f)
