"""Numerical checks of theory/two_forces.tex: random fixed volumes, and menus of plans from the lot-sizing oracle."""
import dataclasses, itertools, json, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ally.instance import CONFIGS, generate
from ally.oracle import Oracle

SCALES = np.array([0, .01, .03, .1, .2, .35, .6, 1, 1.7, 3, 6, 12, 30, 100])


def fixed_volumes(trials=20000, seed=0):
    r = np.random.default_rng(seed)
    R = np.concatenate([[0], np.geomspace(1e-4, 1e4, 600)])
    out = dict(trials=0, case1=0, pairs=0, failures=0)
    for _ in range(trials):
        n = int(r.integers(2, 7)); a = r.uniform(.01, 1, n)
        A = np.full(n, a.sum()) if n == 2 else a + r.uniform(0, 1, n) * (a.sum() - a)
        b = r.uniform(.02, .99) * A.min()
        f = (a[:, None] / (R + A[:, None])).sum(0) - b / (R + b)
        d = np.diff(f); d = np.sign(np.where(abs(d) < 1e-13, 0, d)); d = d[d != 0]
        c1 = (a / A**2).sum() < 1 / b
        ok = f.min() > -1e-12 and (np.diff(d) <= 0).all()
        if abs((a * b / A**2).sum() - 1) > 1e-3: ok &= bool(d[0] > 0) == bool(c1)
        if n == 2:
            s = np.sqrt(a.sum() * b); g = lambda x: (a / (x + A)).sum() - b / (x + b)
            ok &= g(s) >= max(g(s * .99), g(s * 1.01)); out["pairs"] += 1
        out["trials"] += 1; out["case1"] += int(c1); out["failures"] += int(not ok)
    return out


def plan(menu, d):
    v = menu[:, 0] + d * menu[:, 1]
    j = np.flatnonzero(v <= v.min() + 1e-9 * (1 + abs(v.min())))
    return v.min(), menu[j[np.argmax(menu[j, 1])], 1]


def spread(menus, w, c0, phi):
    d = c0
    for _ in range(500):
        Q = sum(k * plan(m, d)[1] for m, k in zip(menus, w))
        if Q <= 1e-9: return None
        e = c0 + phi / Q
        if e > 1e6: return None
        if abs(e - d) < 1e-12 * e: return e
        d = e
    return None


def one(seed, r=.1):
    cfg = CONFIGS["base"]; o = Oracle(generate(cfg, seed), cap=2); L = {}
    for n in (1, 2):
        for S in itertools.combinations(range(6), n):
            z = [o.solve(S, d) for d in cfg.grid]
            L[S] = np.array([(x["value"] - d * x["Q"], x["Q"]) for d, x in zip(cfg.grid, z)])
    c0, dm = cfg.grid[0], cfg.grid[-1]
    solo = [L[(i,)] for i in range(6)]
    phi = r * (dm - c0) * sum(plan(m, c0)[1] for m in solo)
    rows = []
    for S in itertools.combinations(range(6), 2):
        out = [solo[j] for j in range(6) if j not in S]; mine = [solo[j] for j in S]
        curve = []
        for m in SCALES:
            d0 = spread(mine + out, [1, 1] + [m] * 4, c0, phi); dS = spread([L[S]] + out, [1] + [m] * 4, c0, phi)
            if d0 is None or dS is None: curve.append(None); continue
            u = lambda d: sum(plan(x, d)[0] for x in mine)
            U = lambda d: m * sum(plan(x, d)[0] for x in out)
            R0 = m * sum(plan(x, d0)[1] for x in out)
            real = lambda ms, w, d: sum(k * (plan(x, d)[0] - (d - c0) * plan(x, d)[1]) for x, k in zip(ms, w)) + phi
            G = u(d0) - plan(L[S], dS)[0]; B = u(dS) - plan(L[S], dS)[0]
            W = real(mine + out, [1, 1] + [m] * 4, d0) - real([L[S]] + out, [1] + [m] * 4, dS); X = U(dS) - U(d0)
            q = lambda d: sum(plan(x, d)[1] for x in mine)
            t = 1e-6 * (1 + abs(u(d0))); D = dS - d0
            curve.append(dict(m=float(m), d0=d0, dS=dS, G=G, B=B, L=X, base=u(c0) - plan(L[S], c0)[0],
                              ok=bool(abs(G - W - X) < t and (D < -1e-9 or (-t <= X <= R0 * D + t and q(dS) * D - t <= B - G <= q(d0) * D + t)))))
        rows.append(curve)
    return rows


def net(args):
    """How often merging does not add volume (condition (2)), pairs and triples, at every spread of the grid."""
    seed, var = args
    i = generate(CONFIGS["base"], seed)
    if var == "none": i = dataclasses.replace(i, f=i.f * 0, tau=i.tau * 0, K=i.K - i.tau)
    o = Oracle(i, cap=3); g = CONFIGS["base"].grid; L = {}; Z = []
    for n in (1, 2, 3):
        for S in itertools.combinations(range(6), n):
            z = [o.solve(S, d) for d in g]; Z += z; L[S] = np.array([(x["value"] - d * x["Q"], x["Q"]) for d, x in zip(g, z)])
    q = {S: np.array([plan(m, d)[1] for d in g]) for S, m in L.items()}; c = {n: [0, 0, 0, 0] for n in (2, 3)}
    gap = max((x["value"] - x["bound"]) / abs(x["value"]) for x in Z)
    for S in q:
        if len(S) == 1: continue
        s = sum(q[(j,)] for j in S); A = np.array([q[(j,)] + q[tuple(k for k in S if k != j)] for j in S]); t = 1e-6
        ok = (q[S] <= A + t).all(0) & (A <= s + t).all(0); c[len(S)][0] += ok.sum(); c[len(S)][1] += ok.size
        ex = np.maximum((q[S] - A).max(0), (A - s).max(0)) / np.maximum(s, 1e-9)
        c[len(S)][2] += (ex > .05).sum(); c[len(S)][3] += (q[S] > s * 1.05 + t).sum()
    return var, c, gap


def main():
    res = dict(fixed_volumes=fixed_volumes())
    with ProcessPoolExecutor(4) as ex: C = [c for x in ex.map(one, range(4)) for c in x]
    with ProcessPoolExecutor(4) as ex: N = list(ex.map(net, [(s, v) for v in ("base", "none") for s in range(4)]))
    frac = lambda v, n, k: sum(c[n][k] for w, c, _ in N if w == v) / sum(c[n][1] for w, c, _ in N if w == v)
    res["merging_and_volume"] = {f"{v}, size {n}": dict(condition_holds=frac(v, n, 0), violated_by_over_5pct_of_solo_volume=frac(v, n, 2),
        alliance_trades_over_5pct_more_than_members_alone=frac(v, n, 3)) for v in ("base", "none") for n in (2, 3)}
    res["largest_relative_solver_gap"] = max(x[2] for x in N)
    P = [p for c in C for p in c if p]
    res["menus"] = dict(pairs=len(C), points=len(P), no_market=sum(p is None for c in C for p in c), identity_or_bound_failures=sum(not p["ok"] for p in P),
                        spread_falls=sum(p["dS"] < p["d0"] - 1e-9 for p in P))
    res["by_outside_scale"] = [
        dict(m=float(m), n=len(q), median_loss_moved=float(np.median([p["L"] for p in q])), median_G=float(np.median([p["G"] for p in q])), median_price_taking=float(np.median([p["B"] for p in q])),
             median_gain_at_c0=float(np.median([p["base"] for p in q])))
        for k, m in enumerate(SCALES) if (q := [c[k] for c in C if c[k]])]
    full = [c for c in C if all(c)]
    def peak(key):
        n = 0
        for c in full:
            v = np.array([p[key] for p in c]); j = v.argmax(); n += 0 < j < len(v) - 1 and v[j] - max(v[0], v[-1]) > .01 * abs(v[j])
        return int(n)
    res["interior_peak_over_all_scales"] = dict(pairs=len(full), loss_moved=peak("L"), G=peak("G"), price_taking=peak("B"))
    p = ROOT / "results" / "theory" / "two_forces.json"; p.write_text(json.dumps(res, indent=1, default=float)); print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
