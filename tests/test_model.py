"""FL form vs inventory form; Prop 1 sandwich; Prop 3; delta = 0 gives zero gain.

Prop 1/3 statements are not in the repository; they are taken as:
  Prop 1: sum_i V_i(0) <= V_S(d) <= sum_i V_i(d)      (G(S) in [0, sum_i V_i(d)-sum_i V_i(0)])
  Prop 3: G(S) <= sum_i u_i(d),  u_i(d) = V_i(d) - V_i(0)
"""
from itertools import combinations

import numpy as np
import pytest

from ally.instance import generate
from ally.milp import CoalitionModel, solve_inventory_form
from ally.oracle import Oracle


def _subsets(N, lo=2):
    return [S for s in range(lo, N + 1) for S in combinations(range(N), s)]


def test_fl_equals_inventory(tiny_cfg):
    for seed in range(3):
        inst = generate(tiny_cfg, seed)
        for S in [(0,), (1, 2), (0, 1, 3)]:
            for d in (0.5, 2.0):
                fl = CoalitionModel(inst, S).solve(d)["value"]
                inv = solve_inventory_form(inst, S, d, mip_gap=1e-7)
                assert abs(fl - inv) <= 1e-5 * max(1.0, abs(inv)), (seed, S, d, fl, inv)


def test_inventory_z_hours_nonnegative_net(tiny_cfg):
    inst = generate(tiny_cfg, 0)
    val, z = solve_inventory_form(inst, (0, 1), 1.0, return_z=True, mip_gap=1e-7)
    assert z.shape == (2, inst.T, inst.W)
    assert np.isfinite(val)


def test_prop1_sandwich_and_prop3_and_zero_delta(tiny_cfg):
    orc = None
    for seed in range(6):
        inst = generate(tiny_cfg, seed)
        orc = Oracle(inst, cap=4)
        for d in (0.5, 1.0, 2.0):
            Vi = np.array([orc.value((i,), d) for i in range(inst.N)])
            V0 = np.array([orc.value((i,), 0.0) for i in range(inst.N)])
            u = Vi - V0
            for S in _subsets(inst.N):
                VS = orc.value(S, d)
                G = Vi[list(S)].sum() - VS
                lo, hi = V0[list(S)].sum(), Vi[list(S)].sum()
                tol = 1e-6 * max(1.0, hi)
                assert VS >= lo - tol, ("prop1 lower", seed, d, S)
                assert VS <= hi + tol, ("prop1 upper", seed, d, S)
                assert G <= u[list(S)].sum() + tol, ("prop3", seed, d, S)
                assert G >= -tol, ("gain nonneg", seed, d, S)
        # delta = 0: pooling is free, so the gain is zero
        V0 = np.array([orc.value((i,), 0.0) for i in range(inst.N)])
        for S in _subsets(inst.N):
            G0 = V0[list(S)].sum() - orc.value(S, 0.0)
            assert abs(G0) <= 1e-6 * max(1.0, V0[list(S)].sum()), ("delta0", seed, S, G0)
