"""Checks of theory/setups_feed.tex. An alliance feeds the market somewhere in (d, d') if its gross gain g falls from d to d'.
Falls are counted only if they exceed what the solver's bounds allow, so ties between plans cannot produce them."""
import dataclasses, itertools, json, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import highspy
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ally.instance import CONFIGS, Instance, generate
from ally.milp import CoalitionModel
from ally.oracle import Oracle

CFG = CONFIGS["base"]


def small(D, tau, K, f, **kw):
    D = np.asarray(D, float); n, T, W = D.shape
    c = dataclasses.replace(CFG, N=n, T=T, W=W, mip_gap=1e-9, **kw)
    return Instance(D=D, tau=np.asarray(tau, float), K=np.asarray(K, float), f=np.asarray(f, float), cfg=c, seed=0)


def examples():
    i = small(np.full((2, 2, 1), 10.), [2, 2], [12, 12], [20, 20])  # feeds for 1.364 < delta < 7.5
    a = {d: (CoalitionModel(i, (0,)).solve(d)["Q"] + CoalitionModel(i, (1,)).solve(d)["Q"], CoalitionModel(i, (0, 1)).solve(d)["Q"]) for d in (.5, 1., 1.3, 1.4, 2., 4., 7.)}
    j = small(np.array([[2, 0, 1], [1, 2, 0]], float)[:, :, None], [0, 0], [1, 1], [0, 0])
    b = {d: (CoalitionModel(j, (0,)).solve(d)["Q"] + CoalitionModel(j, (1,)).solve(d)["Q"], CoalitionModel(j, (0, 1)).solve(d)["Q"]) for d in (1., 1.9, 2.1, 3., 3.9, 4.1)}
    return dict(setups_two_periods={str(k): v for k, v in a.items()}, chain_three_periods={str(k): v for k, v in b.items()})


def random_small(args):
    """No setups, random firms: largest relative fall of g between neighbouring spreads, by number of periods."""
    T, seed = args; r = np.random.default_rng([T, seed]); bad = 0; n = 60; g = np.linspace(.05, 8, 30)
    for _ in range(n):
        m = int(r.integers(2, 4)); D = r.integers(0, 8, (m, T, 1)); K = r.integers(1, 6, m)
        i = small(D, np.zeros(m), K, np.zeros(m), h=float(r.integers(1, 4)), b=float(r.integers(1, 6)))
        M = [CoalitionModel(i, (k,)) for k in range(m)] + [CoalitionModel(i, range(m))]
        v = np.array([[x.lp(d) for d in g] for x in M]); gain = v[:-1].sum(0) - v[-1]
        bad += bool((np.diff(gain) < -1e-6).any())
    return T, bad, n


def fixed(model, d, y):
    h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1)
    lp = model._lp(d, False); y = np.asarray(y, float); lo = np.zeros(model.nv); up = np.array(lp.col_upper_); lo[:model.ny] = y; up[:model.ny] = y
    lp.col_lower_ = lo; lp.col_upper_ = up; h.passModel(lp); h.run()
    return h.getInfo().objective_function_value


def instance(args):
    seed, var, first = args; i = generate(CFG, seed)
    if var == "none": i = dataclasses.replace(i, f=i.f * 0, tau=i.tau * 0, K=i.K - i.tau)
    o = Oracle(i, cap=2); g = CFG.grid; out = []
    for S in itertools.combinations(range(6), 2):
        if (S[0] + S[1]) % 2 != first: continue
        z = [[o.solve((k,), d) for d in g] for k in S]; s = [o.solve(S, d) for d in g]
        falls = []
        for a in range(len(g) - 1):
            low = sum(x[a]["bound"] for x in z) - s[a]["value"]; up = sum(x[a + 1]["value"] for x in z) - s[a + 1]["bound"]
            if up < low - 1e-6:
                y = [x[a]["y"] for x in z]; M = [o.model((k,)) for k in S]; m = o.model(S)
                gf = [sum(fixed(q, d, w) for q, d, w in zip(M, (d, d), y)) - fixed(m, d, y[0] + y[1]) for d in (g[a], g[a + 1])]
                falls.append(dict(lo=g[a], hi=g[a + 1], fall=low - up, fixed_setups_also_fall=bool(gf[1] < gf[0] - 1e-6), setups_changed=bool(s[a + 1]["y"] != z[0][a + 1]["y"] + z[1][a + 1]["y"]),
                                  setups_alone=sum(sum(x[a + 1]["y"]) for x in z), setups_together=sum(s[a + 1]["y"])))
        out.append(falls)
    return var, out, len(g) - 1


def main():
    res = dict(examples=examples())
    with ProcessPoolExecutor(4) as ex:
        A = ex.map(random_small, [(T, s) for T in (2, 3, 5) for s in range(4)])
        B = list(ex.map(instance, [(s, v, k) for s in range(4) for v in ("base", "none") for k in (0, 1)]))
        A = list(A)
    res["random_no_setups_cases_with_feeding"] = {f"T={T}": f"{sum(b for t, b, _ in A if t == T)} / {sum(n for t, _, n in A if t == T)}" for T in (2, 3, 5)}
    for v in ("base", "none"):
        P = [p for w, o, _ in B if w == v for p in o]; F = [f for p in P for f in p]; n = len(P) * B[0][2]
        res[v] = dict(pairs=len(P), pairs_that_feed_somewhere=sum(bool(p) for p in P), intervals=n, certified_feeding_intervals=len(F), setups_changed=sum(f["setups_changed"] for f in F),
                      fewer_setups_together=sum(f["setups_together"] < f["setups_alone"] for f in F), more_setups_together=sum(f["setups_together"] > f["setups_alone"] for f in F),
                      also_with_members_setups_fixed=sum(f["fixed_setups_also_fall"] for f in F), by_interval={f"{a}-{b}": sum(f["lo"] == a for f in F) for a, b in zip(CFG.grid, CFG.grid[1:])})
    (ROOT / "results/theory/setups_feed.json").write_text(json.dumps(res, indent=1, default=float)); print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
