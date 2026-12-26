"""The exact no-alliance benchmark against direct solves and its own monotonicity."""
import numpy as np

from ally.bnb import solve_bnb
from ally.control import exact_control
from ally.instance import CONFIGS, generate


def test_matches_direct_solves():
    for name, seed in (("base", 2), ("h3", 2), ("cv5", 5)):
        inst = generate(CONFIGS[name], seed)
        d = np.sort(np.random.default_rng(seed).uniform(0.5, 5.0, 25))
        W, Qlo, Qhi = exact_control(inst, d)
        s = [[solve_bnb(inst, (i,), x, gap=1e-10) for i in range(inst.N)] for x in d]
        assert np.allclose(W, [sum(y["value"] for y in r) for r in s], rtol=0, atol=1e-5)
        q = np.array([sum(y["Q"] for y in r) for r in s])
        assert (q >= Qlo - 1e-5).all() and (q <= Qhi + 1e-5).all()
        assert (np.diff(Qhi) <= 1e-6).all()


def test_missed_volume_is_found():
    """h3, seed 2: the earlier envelope reported a volume that was too large at 4.04."""
    W, Qlo, Qhi = exact_control(generate(CONFIGS["h3"], 2), [4.04])
    assert W[0] <= 41781.19 and Qhi[0] <= 876.47
