"""The specialised solver against HiGHS on both small and base-size problems."""
import numpy as np

from ally.bnb import solve_bnb
from ally.instance import CONFIGS, Config, generate
from ally.milp import CoalitionModel


def check(inst, S, d, gap):
    a = solve_bnb(inst, S, d, gap=gap)
    b = CoalitionModel(inst, S, mip_gap=gap).solve(d)
    tol = 2 * gap * abs(b["value"]) + 1e-6
    assert a["optimal"] and b["optimal"]
    assert abs(a["value"] - b["value"]) <= tol
    assert a["bound"] <= b["value"] + 1e-6 and b["bound"] <= a["value"] + 1e-6
    assert abs(a["C"] + d * a["Q"] - a["value"]) < 1e-6
    # V has a supergradient Q: the plan stays an upper bound at another delta
    d2 = d * 1.3
    v2 = CoalitionModel(inst, S, mip_gap=gap).solve(d2)
    assert a["C"] + d2 * a["Q"] >= v2["bound"] - tol


def test_small_tight_gap():
    r = np.random.default_rng(0)
    for seed in range(6):
        cfg = Config(name="tiny", N=4, T=4, W=4, noise_sd=0.5, h=float(r.choice([1.0, 3.0])))
        inst = generate(cfg, seed)
        for S in [(0,), (1, 2), (0, 1, 3), (0, 1, 2, 3)]:
            check(inst, S, float(r.uniform(0.0, 8.0)), 1e-7)


def test_base_size():
    r = np.random.default_rng(1)
    for name in ("base", "h3", "cv5", "tbo"):
        inst = generate(CONFIGS[name], 999)
        for k in (2, 3):
            S = tuple(sorted(r.choice(10, k, replace=False)))
            check(inst, S, float(r.uniform(0.5, 5.0)), 1e-4)
