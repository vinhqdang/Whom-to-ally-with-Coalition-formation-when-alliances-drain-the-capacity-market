"""Exploration on already used seeds: how much do alliances that feed or drain the market matter with six firms?
Usage: feeding_matters_probe.py solve SEED | analyse
Real cost of a partition: non-market cost + c0*volume + phi (if the market is used) + coordination cost."""
import itertools, json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ally.instance import CONFIGS, generate
OUT = ROOT / "results" / "probe_feeding"
CFG = CONFIGS["base"]; N = 6; CAP = 4; SEEDS = range(12); C0, DM = CFG.c0, CFG.dmax
KS, RS = (.1, .2, .4), (.05, .1, .15, .2)


def solve(seed):
    from ally.oracle import Oracle
    o = Oracle(generate(CFG, seed), cap=CAP); L = []; gap = 0
    for n in range(1, CAP + 1):
        for S in itertools.combinations(range(N), n):
            z = [o.solve(S, d) for d in CFG.grid]; gap = max(gap, *(x["gap"] for x in z))
            L.append([list(S), [(x["value"] - d * x["Q"], x["Q"]) for d, x in zip(CFG.grid, z)]])
    OUT.mkdir(exist_ok=True); (OUT / f"menus_{seed}.json").write_text(json.dumps(dict(max_gap=float(gap), menus=L)))


def partitions(x):
    if not x: yield (); return
    for k in range(CAP):
        for c in itertools.combinations(x[1:], k):
            for p in partitions([z for z in x[1:] if z not in c]): yield ((x[0], *c),) + p


class Market:
    def __init__(self, menus, r, k):
        self.m = menus; self.memo = {}
        solo = [menus[(i,)] for i in range(N)]
        self.phi = r * (DM - C0) * sum(self.plan((i,), C0)[1] for i in range(N))
        self.kappa = k * np.mean([(x[:, 0] + DM * x[:, 1]).min() - x[:, 0].min() for x in solo])

    def plan(self, S, d):
        x = self.m[S]; v = x[:, 0] + d * x[:, 1]; j = np.flatnonzero(v <= v.min() + 1e-9 * (1 + abs(v.min()))); q = x[j, 1].max()
        return v.min(), q

    def coord(self, S): return self.kappa * len(S) * (len(S) - 1) / 2

    def spread(self, p):
        p = tuple(sorted(p))
        if p not in self.memo:
            d = C0
            for _ in range(300):
                Q = sum(self.plan(S, d)[1] for S in p); e = min(DM, C0 + self.phi / Q) if Q > 1e-9 else DM
                if e - d < 1e-12: break
                d = e
            self.memo[p] = d
        return self.memo[p]

    def pays(self, S, d): return self.plan(S, d)[0] + self.coord(S)

    def real(self, p):
        d = self.spread(p); z = [self.plan(S, d) for S in p]; Q = sum(q for _, q in z)
        return sum(v for v, _ in z) - (d - C0) * Q + self.phi * (Q > 1e-9) + sum(map(self.coord, p))

    def holds(self, p, S):
        if len(S) == 1: return True
        s = 0
        for i in S:
            rest = tuple(x for x in S if x != i); q = [T for T in p if T != S] + [(i,), rest]
            s += self.plan((i,), self.spread(q))[0]
        return s >= self.pays(S, self.spread(p)) - 1e-6 * abs(s)


def analyse():
    P = [tuple(sorted(p)) for p in partitions(list(range(N)))]; solo = tuple((i,) for i in range(N)); rows = []; gaps = []
    for seed in SEEDS:
        z = json.loads((OUT / f"menus_{seed}.json").read_text()); gaps.append(z["max_gap"]); menus = {tuple(S): np.array(x) for S, x in z["menus"]}
        for r in RS:
            for k in KS:
                m = Market(menus, r, k); real = {p: m.real(p) for p in P}; opt = min(P, key=real.get); pot = real[solo] - real[opt]; tol = 1e-6 * real[solo]
                c = dict(merges=0, useful=0, useful_missed=0, useful_missed_spread_falls=0, wasteful=0, wasteful_made=0, wasteful_made_spread_rises=0, spread_falls=0, capped=0); lost = []; waste = []; profitable = {}
                for p in P:
                    d = m.spread(p); profitable[p] = []
                    for A, B in itertools.combinations(p, 2):
                        if len(A) + len(B) > CAP: continue
                        S = tuple(sorted(A + B)); q = tuple(sorted([T for T in p if T not in (A, B)] + [S])); e = m.spread(q)
                        gain = m.pays(A, d) + m.pays(B, d) - m.pays(S, e); W = real[p] - real[q]
                        if gain > tol: profitable[p].append((gain, q))
                        c["merges"] += 1; c["spread_falls"] += e < d - 1e-9; c["capped"] += max(d, e) >= DM - 1e-9
                        if W > tol:
                            c["useful"] += 1
                            if gain < -tol: c["useful_missed"] += 1; c["useful_missed_spread_falls"] += e < d - 1e-9; lost.append(W)
                        if W < -tol:
                            c["wasteful"] += 1
                            if gain > tol: c["wasteful_made"] += 1; c["wasteful_made_spread_rises"] += e > d + 1e-9; waste.append(-W)
                stable = [p for p in P if not profitable[p] and all(m.holds(p, S) for S in p)]
                g = solo
                while profitable[g]: g = max(profitable[g])[1]
                rel = lambda x: 100 * (x - real[opt]) / real[opt]
                rows.append(dict(seed=seed, r=r, k=k, **{a: int(b) for a, b in c.items()}, mean_missed_pct=float(100 * np.mean(lost) / real[solo]) if lost else 0., mean_waste_pct=float(100 * np.mean(waste) / real[solo]) if waste else 0.,
                    potential_pct=float(100 * pot / real[solo]), n_stable=len(stable), opt_stable=opt in stable, opt_holds=all(m.holds(opt, S) for S in opt), opt_solo=opt == solo,
                    opt_blocks=[len(S) for S in opt], solo_spread=float(m.spread(solo)), opt_spread=float(m.spread(opt)),
                    loss_best=float(rel(min(real[p] for p in stable))) if stable else None, loss_worst=float(rel(max(real[p] for p in stable))) if stable else None, loss_solo=float(rel(real[solo])),
                    loss_greedy=float(rel(real[g])), greedy_spread=float(m.spread(g)), greedy_holds=all(m.holds(g, S) for S in g)))
    (OUT / "summary.json").write_text(json.dumps(dict(max_solver_gap=max(gaps), partitions=len(P), rows=rows), indent=0))
    print("max gap", max(gaps), "partitions", len(P))
    print("r k | merges: spread falls% capped% | useful missed% (of those spread falls%) size% | wasteful made% size% | potential% opt=solo opt holds, stable | none stable | loss best, worst, solo, greedy (median) | spread solo opt greedy")
    for r in RS:
        for k in KS:
            R = [x for x in rows if x["r"] == r and x["k"] == k]; s = lambda a: sum(x[a] for x in R); f = lambda a: np.median([x[a] for x in R if x[a] is not None]) if any(x[a] is not None for x in R) else float("nan")
            print(r, k, "| %.0f %.0f | %.0f (%.0f) %.2f | %.0f %.2f | %.2f %d %d %d | %d | %.2f %.2f %.2f %.2f | %.2f %.2f %.2f" % (100 * s("spread_falls") / s("merges"), 100 * s("capped") / s("merges"),
                100 * s("useful_missed") / max(1, s("useful")), 100 * s("useful_missed_spread_falls") / max(1, s("useful_missed")), f("mean_missed_pct"), 100 * s("wasteful_made") / max(1, s("wasteful")), f("mean_waste_pct"),
                f("potential_pct"), s("opt_solo"), s("opt_holds"), s("opt_stable"), sum(x["n_stable"] == 0 for x in R), f("loss_best"), f("loss_worst"), f("loss_solo"), f("loss_greedy"), f("solo_spread"), f("opt_spread"), f("greedy_spread")))


if __name__ == "__main__":
    solve(int(sys.argv[2])) if sys.argv[1] == "solve" else analyse()
