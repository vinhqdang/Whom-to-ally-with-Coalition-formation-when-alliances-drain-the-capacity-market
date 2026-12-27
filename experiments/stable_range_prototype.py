"""Prototype: cheapest and dearest stable partition when the spread takes finitely many values (ticks).
Stable: no two blocks gain by merging and no block gains by splitting in two (money can be shared inside a block).
Usage: check SEED (six firms, against all 196 partitions) | menus N SEED PART PARTS | run N SEED"""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix
ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "experiments")]
from ally.instance import CONFIGS, generate
CFG = CONFIGS["base"]; CAP = 4; G = np.array(CFG.grid); C0, DM = CFG.c0, CFG.dmax; OUT = ROOT / "results" / "stable_range"


def blocks(N): return [S for n in range(1, CAP + 1) for S in itertools.combinations(range(N), n)]


class Game:
    def __init__(self, N, menus, r, k):
        self.N = N; self.B = blocks(N); self.ix = {S: j for j, S in enumerate(self.B)}
        plans = [np.array(menus[S]) for S in self.B]; self.V = np.array([(x[:, :1] + x[:, 1:] * G).min(0) for x in plans])
        self.q = np.array([np.where(x[:, :1] + x[:, 1:] * G <= v + 1e-9 * (1 + abs(v)), x[:, 1:], -1).max(0) for x, v in zip(plans, self.V)])
        self.phi = r * (DM - C0) * self.q[:N, 0].sum(); self.h = np.r_[np.inf, self.phi / (G[1:-1] - C0), -1.]
        n = np.array([len(S) for S in self.B]); solo = np.array([x[:, 0].min() for x in plans[:N]])
        self.U = self.V + (k * np.mean(self.V[:N, -1] - solo) * n * (n - 1) / 2)[:, None]
        self.real = self.U - (G - C0) * self.q

    def level(self, Q): return int(np.flatnonzero(Q >= self.h - 1e-7)[0])
    def cost(self, p): l = self.level(self.q[p].sum(0)); return self.real[p, l].sum() + self.phi

    def need(self, old, new, l):
        """First tick at which the change old -> new no longer pays, given spread G[l] now; volume must stay below h before it."""
        ok = self.U[new].sum(0) >= self.U[old, l].sum() * (1 - 1e-9); return int(ok.argmax()) if ok.any() else len(G)

    def splits(self, j):
        S = self.B[j]
        for n in range(1, len(S) // 2 + 1):
            for T in itertools.combinations(S, n):
                if 2 * n < len(S) or T[0] == S[0]: yield [self.ix[T], self.ix[tuple(x for x in S if x not in T)]]

    def merge(self, a, b): return self.ix.get(tuple(sorted(self.B[a] + self.B[b])))

    def pays(self, p, l, Q, old, new): return self.level(Q + self.q[new].sum(0) - self.q[old].sum(0)) < self.need(old, new, l)

    def stable(self, p):
        Q = self.q[p].sum(0); l = self.level(Q)
        return not any(self.pays(p, l, Q, [j], s) for j in p for s in self.splits(j)) and not any(
            self.pays(p, l, Q, [a, b], [m]) for a, b in itertools.combinations(p, 2) if (m := self.merge(a, b)) is not None)

    def solve_level(self, l, sign, cutoff, limit=60):
        """min sign*cost over stable partitions with spread G[l]; merger conditions are added when violated."""
        n = len(self.B); rows, lo, hi = [], [], []; top = [np.sort(self.q[:, d])[-self.N:].sum() for d in range(len(G))]
        def add(row, a, b): rows.append(row); lo.append(a); hi.append(b)
        for i in range(self.N): add({j: 1. for j in range(n) if i in self.B[j]}, 1, 1)
        vol = [dict(enumerate(self.q[:, d])) for d in range(len(G))]
        for d in range(1, l): add(vol[d], -np.inf, self.h[d] - 2e-7)
        if l < len(G) - 1: add(vol[l], self.h[l], np.inf)
        ub = np.ones(n)
        def forbid(old, new):
            t = self.need(old, new, l)
            if t == len(G): add({j: 1. for j in old}, -np.inf, len(old) - 1); return
            shift = self.q[new].sum(0) - self.q[old].sum(0)
            for d in range(1, t):
                M = top[d] + abs(shift[d]); row = dict(vol[d]); 
                for j in old: row[j] += M
                add(row, -np.inf, self.h[d] - 2e-7 - shift[d] + M * len(old))
        for j in range(self.N, n):
            for s in self.splits(j):
                t = self.need([j], s, l)
                if t == len(G): ub[j] = 0; break
            else:
                for s in self.splits(j): forbid([j], s)
        done = set(); rounds = 0
        while True:
            rounds += 1; I = [i for i, r in enumerate(rows) for _ in r]; J = [j for r in rows for j in r]; X = [v for r in rows for v in r.values()]
            z = milp(sign * self.real[:, l], integrality=np.ones(n), bounds=Bounds(0, ub), constraints=LinearConstraint(coo_matrix((X, (I, J)), (len(rows), n)).tocsr(), lo, hi), options=dict(time_limit=limit, mip_rel_gap=1e-7))
            if z.status == 2: return None, rounds, True
            if z.x is None: return None, rounds, False
            p = list(np.flatnonzero(z.x > .5)); Q = self.q[p].sum(0); new = 0
            if z.status == 0 and z.fun + sign * self.phi >= cutoff: return None, rounds, True
            for a, b in itertools.combinations(p, 2):
                m = self.merge(a, b)
                if m is not None and (a, b) not in done and self.pays(p, l, Q, [a, b], [m]): done.add((a, b)); forbid([a, b], [m]); new += 1
            if not new: return p, rounds, z.status == 0

    def extreme(self, sign):
        best, val, rounds, proved = None, np.inf, 0, True
        for l in range(1, len(G)):
            p, r, ok = self.solve_level(l, sign, val); rounds += r; proved &= ok
            if p is not None and sign * self.cost(p) < val: best, val = p, sign * self.cost(p)
        return best, sign * val, rounds, proved


def partitions(N, x):
    if not x: yield (); return
    for k in range(CAP):
        for c in itertools.combinations(x[1:], k):
            for p in partitions(N, [z for z in x[1:] if z not in c]): yield ((x[0], *c),) + p


if __name__ == "__main__":
    a = sys.argv; OUT.mkdir(exist_ok=True)
    if a[1] == "check":
        menus = {tuple(S): x for S, x in json.loads((ROOT / f"results/probe_feeding/menus_{a[2]}.json").read_text())["menus"]}; out = []
        for r in (.05, .1, .15, .2):
            for k in (.1, .4):
                g = Game(6, menus, r, k); c = [g.cost(p) for p in ([g.ix[S] for S in q] for q in partitions(6, list(range(6)))) if g.stable(p)]
                for sign, f in ((1, min), (-1, max)):
                    p, v, n, ok = g.extreme(sign); t = f(c) if c else None
                    out.append(dict(seed=int(a[2]), r=r, k=k, sign=sign, enum=t, milp=None if p is None else float(v), rounds=n, proved=bool(ok), stable=p is None or bool(g.stable(p)), same=(t is None and p is None) or (t is not None and p is not None and abs(t - v) < 1e-6 * abs(t))))
        (OUT / f"check_{a[2]}.json").write_text(json.dumps(out, default=lambda x: x.item())); print(a[2], "cases", len(out), "same", sum(x["same"] for x in out), "proved", sum(x["proved"] for x in out), "no stable", sum(x["enum"] is None for x in out))
    elif a[1] == "menus":
        import dataclasses
        from ally.oracle import Oracle
        N, seed, part, parts = map(int, a[2:]); o = Oracle(generate(CFG, seed), cap=CAP); L = []; gap = 0
        for S in blocks(N)[part::parts]:
            z = [o.solve(S, d) for d in CFG.grid]; gap = max(gap, *(x["gap"] for x in z)); L.append([S, [(x["value"] - d * x["Q"], x["Q"]) for d, x in zip(CFG.grid, z)]])
        (OUT / f"menus_N{N}_s{seed}_{part}.json").write_text(json.dumps(dict(gap=float(gap), menus=L)))
    else:
        N, seed = int(a[2]), int(a[3]); menus = {}
        for f in OUT.glob(f"menus_N{N}_s{seed}_*.json"): menus.update({tuple(S): x for S, x in json.loads(f.read_text())["menus"]})
        for r, k in ((.05, .2), (.1, .2), (.15, .2)):
            g = Game(N, menus, r, k)
            for sign in (1, -1):
                t = time.time(); p, v, n, ok = g.extreme(sign); print(N, seed, r, k, "best" if sign > 0 else "worst", None if p is None else (round(float(v), 1), [g.B[j] for j in p], bool(g.stable(p))), "milps", n, "proved", ok, "s %.1f" % (time.time() - t), flush=True)
