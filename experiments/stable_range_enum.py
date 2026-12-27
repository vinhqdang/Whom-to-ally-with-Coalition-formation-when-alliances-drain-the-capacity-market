"""Enumerate all partitions (blocks of at most 4), sort by cost, and scan from each end until a stable one appears. Usage: N SEED"""
import json, sys, time
import numpy as np
from stable_range_prototype import Game, OUT, partitions
N, seed = int(sys.argv[1]), int(sys.argv[2]); menus = {}
for f in OUT.glob(f"menus_N{N}_s{seed}_*.json"): menus.update({tuple(S): x for S, x in json.loads(f.read_text())["menus"]})
t = time.time(); g = Game(N, menus, .1, .2); P = [[g.ix[S] for S in p] for p in partitions(N, list(range(N)))]
A = np.full((len(P), N), len(g.B)); 
for i, p in enumerate(P): A[i, :len(p)] = p
print("partitions", len(P), "listed in %.1f s" % (time.time() - t), flush=True)
for r, k in ((.05, .2), (.1, .2), (.15, .2)):
    g = Game(N, menus, r, k); t = time.time(); q = np.vstack([g.q, np.zeros(g.q.shape[1])]); c = np.vstack([g.real, np.zeros(g.q.shape[1])])
    l = (q[A].sum(1) >= g.h - 1e-7).argmax(1); cost = c[A, l[:, None]].sum(1) + g.phi; o = np.argsort(cost); res = [f"cheapest partition {cost[o[0]]:.1f}"]
    for name, order in (("best stable", o), ("worst stable", o[::-1])):
        n, i = next(((n, i) for n, i in enumerate(order) if g.stable(P[i])), (len(P), None)); res.append(f"{name} {cost[i]:.1f} after {n + 1}: {[g.B[j] for j in P[i]]}" if i is not None else f"{name}: none")
    print(r, k, "; ".join(res), "| %.1f s" % (time.time() - t), flush=True)
