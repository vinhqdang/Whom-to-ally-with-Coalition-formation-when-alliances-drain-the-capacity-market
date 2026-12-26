"""harm_cell against an economy whose equilibria are known in closed form."""
import numpy as np

from ally.harm import harm_cell

C0, DMAX = 0.5, 5.0


def economy(lines, d):
    v = np.array([C + d * q for C, q in lines])
    i = v.argmin(0)
    return v.min(0), np.array([q for _, q in lines])[i]


def test_known_harm():
    # Ban: one plan (100, Q=10). Allow: also (112, Q=2), i.e. rho = 12/8 = 1.5 > c0.
    # phi = 5: ban d = 1.0, cost 110. Allow: d = 1 would keep the first plan (indifference
    # at d = 1.5), so both plans are equilibria: d = 1.0 and d = 3.0 (cost 118).
    # phi = 11: ban d = 1.6, cost 116. Allow: first plan is left, d = 5 (capped), cost 122.
    d = np.linspace(C0, DMAX, 451)
    ban, allow = [(100., 10.)], [(100., 10.), (112., 2.)]
    W0, Q0 = economy(ban, d)
    WA, QA = economy(allow, d)
    z = np.zeros_like(d)
    a = harm_cell(d, WA, QA, z, d, W0, Q0, 5.0, C0, DMAX)
    assert a["h"] <= 0.0                       # the good equilibrium survives
    b = harm_cell(d, WA, QA, z, d, W0, Q0, 11.0, C0, DMAX)
    true = 122 / 116 - 1
    assert true - 0.005 < b["h"] <= true + 1e-12
    assert b["stable"] and not b["open"]
    assert abs((b["spread_loss"] - b["direct"]) - b["h"]) < 1e-9
    bad = harm_cell(d, WA, QA, z + 1.0, d, W0, Q0, 11.0, C0, DMAX)
    assert not bad["stable"]


def test_certificate_never_overstates():
    """h <= cheapest allow / dearest ban - 1 for random step economies and coarse grids."""
    r = np.random.default_rng(3)
    harmful = 0
    for _ in range(2000):
        ban = [(100 + r.uniform(0, 10), r.uniform(1, 12)) for _ in range(3)]
        allow = ban + [(100 + r.uniform(0, 25), r.uniform(0.3, 8)) for _ in range(3)]
        phi = r.uniform(0.5, 25)

        def costs(lines):
            out = []
            for C, q in lines:
                d = min(DMAX, C0 + phi / q)
                if C + d * q <= min(c + d * x for c, x in lines) + 1e-9:
                    out.append(C + d * q)
            return out
        ta, tb = costs(allow), costs(ban)
        if not ta or not tb:
            continue
        g = np.r_[C0, np.sort(r.uniform(C0, DMAX, 12)), DMAX]
        cd = np.linspace(C0, DMAX, 80)
        WA, QA = economy(allow, g)
        W0, Q0 = economy(ban, cd)
        c = harm_cell(g, WA, QA, 0 * g, cd, W0, Q0, phi, C0, DMAX)
        assert c["h"] <= min(ta) / max(tb) - 1 + 1e-9
        assert c["benefit"] <= 1 - max(ta) / min(tb) + 1e-9
        harmful += c["h"] > 0
    assert harmful > 50
