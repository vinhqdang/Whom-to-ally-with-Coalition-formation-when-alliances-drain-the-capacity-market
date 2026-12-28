"""Brute-force check of the two small instances in theory/setup_scale.tex.

One path, four periods, K = 3, no overtime, no backlog at the end, setup weights per period, quantities on a grid
of 1/4. Plant 1 may lend in period 1 and plant 2 in period 3, at w per hour. Prints the least absolute leaving
cost D for which a durable plan with a positive total saving exists, next to the formula.
"""
import itertools
import numpy as np

G, K, BIG, W = 0.25, 3.0, 1e6, 1.0
LEV = np.arange(0, 4 + G, G)


def plans(d, f, back, kap, cap):
    """All plans of one plant: (stocks before each period, cost from each period on)."""
    x = np.array(list(itertools.product(*[LEV[LEV <= c + 1e-9] for c in cap])))
    s = np.cumsum(x - d, axis=1)
    c = kap * f * (x > 0) + back * np.maximum(-s, 0) + BIG * np.maximum(s, 0)
    c[:, 3] += np.where(s[:, 3] < -1e-9, BIG, 0)
    pre = np.hstack([np.zeros((len(x), 1)), s[:, :3]])
    rest = np.cumsum(c[:, ::-1], axis=1)[:, ::-1]
    ok = rest[:, 0] < BIG / 2
    return pre[ok], rest[ok]


def value(d, f, back, kap):
    """V(t, s) for stocks reachable with or without borrowed hours."""
    V = [dict() for _ in range(5)]
    grid = np.arange(-12, 5, G)
    V[4] = {s: (BIG if s < -1e-9 else 0.0) for s in grid}
    for t in (3, 2, 1, 0):
        for s in grid:
            best = BIG
            for x in LEV[LEV <= K]:
                e = s + x - d[t]
                if e in V[t + 1]:
                    best = min(best, kap * f[t] * (x > 0) + back[t] * max(-e, 0) + BIG * max(e, 0) + V[t + 1][e])
            V[t][s] = best
    return V


def least_D(inst, kap, gam):
    val = [value(*p, kap) for p in inst]
    best = np.inf
    for g1, g2 in itertools.product(np.arange(0, 1 + G, G), repeat=2):
        need, need_pos = [], []
        for p, (give, take) in enumerate(((0, 2), (2, 0))):
            g = (g1, g2)
            cap = np.full(4, K)
            cap[give] -= g[p]
            cap[take] += g[1 - p]
            pre, rest = plans(*inst[p], kap, cap)
            rest = rest + W * g[p] * (np.arange(4) <= give)
            V0 = val[p][0][0.0]
            gain = V0 - rest[:, 0]
            v = np.array([[val[p][t][s] for t, s in zip((1, 2, 3), row[1:])] for row in pre])
            D = np.maximum((rest[:, 1:] - v).max(axis=1) - gam * gain, 0)
            keep = gain >= -1e-9
            need.append(D[keep].min() if keep.any() else np.inf)
            pos = gain > 1e-9
            need_pos.append(D[pos].min() if pos.any() else np.inf)
        best = min(best, max(need_pos[0], need[1]), max(need[0], need_pos[1]))
    return best


a = lambda *z: np.array(z, float)
# A: both save one setup of weight 1 (period 2 for plant 2, period 4 for plant 1); returning costs hours only.
A = [(a(0, 0, 4, 0), a(0, 0, 0, 1), a(0, 0, 0, 0)), (a(4, 0, 0, 0), a(0, 1, 1, 1), a(0, BIG, BIG, BIG))]
# N: each saves a setup of weight 2; plant 2 needs all its hours in period 3, so returning costs a setup of weight 1.
N = [(a(0, 0, 4, 0), a(0, 0, 0, 2), a(0, 0, 0, 0)), (a(4, 0, 3, 0), a(0, 2, 0, 1), a(0, BIG, 0, BIG))]

if __name__ == "__main__":
    for gam in (0.0, 0.5):
        for kap in (0.5, 1.5, 2.0, 3.0, 4.0, 10.0):
            fa = max(W - gam * (kap - W), 0) if kap > W else np.inf
            fn = max(kap + W - gam * (kap - W), 0) if kap > W else np.inf
            print(f"gamma {gam} kappa {kap:5}: A {least_D(A, kap, gam):6.2f} formula {fa:6.2f} |"
                  f" N {least_D(N, kap, gam):6.2f} formula {fn:6.2f}")
