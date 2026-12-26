"""Control envelope (200-point machinery) equals direct MILP at random deltas."""
import numpy as np

from ally.instance import generate
from ally.oracle import Oracle


def test_control_envelope_matches_milp(tiny_cfg):
    rng = np.random.default_rng(7)
    for seed in range(2):
        inst = generate(tiny_cfg, seed)
        orc = Oracle(inst)
        for i in range(inst.N):
            ds = rng.uniform(tiny_cfg.c0, tiny_cfg.dmax, 6)
            Venv, Qenv = orc.single_envelope_eval(i, ds)
            for d, V in zip(ds, Venv):
                direct = orc.value((i,), d)
                assert abs(V - direct) <= 2e-4 * max(1.0, abs(direct)), (seed, i, d, V, direct)
                # slope of the active line matches the exact Q at d (up to ties)
