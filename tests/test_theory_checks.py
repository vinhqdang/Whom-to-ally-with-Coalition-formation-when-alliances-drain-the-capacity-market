"""Fast checks of experiments/theory_checks.py (under a minute): part B on small lists, the
point-evaluation recursion on one plant, the deadzone claim on one H, and the jump solver
against the stay.py pair MILP."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import theory_checks as tc  # noqa: E402
from ally import stay as S  # noqa: E402


def test_partition_reduction_small():
    for a in ([1, 2, 3], [1, 1, 4], [4, 5, 1], [3, 4, 4, 1]):
        claim, _, A, best = tc.subset_claim(a)
        H = tc.hard_instance(a)
        full = tc.hard_solve(H, root_only=False)
        root = tc.hard_solve(H, root_only=True)
        assert abs(full["S"] - claim) <= 1e-6, (a, full)
        assert abs(root["S"] - claim) <= 1e-6, (a, root)


def test_point_recursion_matches_exact_one_plant():
    inst = S.generate_stay(S.STAY["stay_k1"], 0)
    i = 0
    Vex = S.values(inst, i)
    pe = tc.PointEval(inst, i)
    rng = np.random.default_rng(3)
    for n in range(0, S.NN, 3):
        lo = -float(inst.cum[i, S.PARENT[n]]) if S.PARENT[n] >= 0 else 0.0
        for s in rng.uniform(lo, float(inst.M[i]), 5):
            ex = float(S._ev(Vex[n], float(s)))
            assert abs(pe.V(n, float(s)) - ex) <= 1e-6 * max(1.0, abs(ex))


def test_deadzone_claims_h100():
    H = 100.0
    sigma, w = 10.0, 4.0
    T1 = (1 - 2 * sigma / H) * w / sigma
    s_ir, _ = tc.deadzone_S(H, 1e9)
    assert abs(s_ir - 2 * (sigma - w)) <= 1e-6
    s_low, _ = tc.deadzone_S(H, T1 - 1e-3)
    assert abs(s_low) <= 1e-6
    s_high, _ = tc.deadzone_S(H, w / sigma + 1e-3)
    assert abs(s_high - 2 * (sigma - w)) <= 1e-6


def test_jump_solver_matches_pair_milp_and_is_monotone():
    inst = S.generate_stay(S.STAY["stay_k1"], 0)
    prep = S.Prepared(inst)
    i, j = 0, 1
    ir = S.solve_pair(inst, i, j, "ir", prep=prep, abs_gap=1e-7)
    s_ir = ir["S_inc"]
    plants = [tc.stay_plant(inst, prep, p) for p in (i, j)]
    tree = tc.stay_tree()
    st = S.solve_pair(inst, i, j, "stay", gamma=0.0, delta=0.0, prep=prep, abs_gap=1e-7)
    # delta = 0 must already reach the surplus of the stay arm
    d_at = tc.min_delta(tree, plants, 0.0, st["S_inc"] - 1e-6, abs_gap=1e-9)["D"]
    assert d_at is not None and d_at <= 1e-6
    ds = [tc.min_delta(tree, plants, 0.0, f * s_ir, abs_gap=1e-7)["D"] for f in (0.3, 0.6, 0.9)]
    assert all(d is not None for d in ds)
    assert ds[0] <= ds[1] + 1e-6 <= ds[2] + 2e-6
