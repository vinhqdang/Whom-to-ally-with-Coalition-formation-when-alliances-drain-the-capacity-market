"""Can a simple policy remove the bad stable partitions? Exploration on seeds already used; levels fixed before the first run.
fee f:    every alliance pays f% of the mean single-firm cost per member beyond the first; the money is given back in equal parts.
fund s:   the share s of the market's fixed cost is paid by equal dues of all firms, so the spread only has to cover the rest.
harm:     a group that changes pays the cost it causes to all others (reference only).
Real cost never counts transfers. Gaps are relative to the cheapest partition without policy, so they can be negative.
Usage: policy_probe.py VARIANT SEED R | summary   (R: .05, .1, .15)"""
import itertools, json, sys
from collections import defaultdict
import numpy as np
from trap_decomposition import C0, CAP, DM, G, PAY, ROOT, T, h_vector, load, partitions, redivisions
OUT = ROOT / "results" / "policy_probe"
POLICIES = [("none", 0)] + [("fee", f) for f in (.25, .5, 1, 2, 3, 5)] + [("fund", s) for s in (.25, .5, .75, .9, 1)] + [("harm", 0)]


def main(var, seed, r):
    N, B, ix, V, Q, V0 = load(var, seed); e = len(B); n = np.array([len(S) for S in B] + [0]); P = list(partitions(list(range(N))))
    I = np.full((len(P), N), e)
    for p, x in enumerate(P): I[p, :len(x)] = [ix[S] for S in x]
    QP = sum(Q[I[:, j]] for j in range(N)); memo = {}
    def ways(S, full):
        if (S, full) not in memo: memo[S, full] = redivisions(S, ix, e, full)
        return memo[S, full]
    rows = []; phi = r * (DM - C0) * Q[:N, 0].sum()
    for k in (.1, .2, .4):
        U = V + k * np.mean(V[:N, -1] - V0[:N]) * (n * (n - 1) / 2)[:, None]; W0 = U - (G - C0) * Q; ref = None
        for kind, x in POLICIES:
            h = h_vector(phi * (1 - x)) if kind == "fund" else h_vector(phi)
            if kind == "fund" and x == 1: h[0] = 0
            pay = U + (x / 100 * V[:N, -1].mean() * np.maximum(n - 1, 0))[:, None] if kind == "fee" else U
            lev = (QP >= h - 1e-7).argmax(1); real = sum(W0[I[:, j], lev] for j in range(N)) + phi
            if ref is None: ref = real.min()
            def stable(p, full):
                L = lev[p]; b = P[p]
                for O, W in [((S,), ways(S, True)) for S in b if len(S) > 1] + [((A, D), ways(tuple(sorted(A + D)), full)) for A, D in itertools.combinations(b, 2) if full or len(A) + len(D) <= CAP]:
                    o = [ix[S] for S in O]; l = (QP[p] - Q[o].sum(0) + Q[W[:, 0]] + Q[W[:, 1]] >= h - 1e-7).argmax(1); new = pay[W[:, 0], l] + pay[W[:, 1], l]; old = pay[o, L].sum()
                    if kind == "harm":
                        rest = [ix[S] for S in b if S not in O]; new = old + W0[W[:, 0], l] + W0[W[:, 1], l] + W0[rest][:, l].sum(0) - W0[[ix[S] for S in b], L].sum()
                    if (new < PAY * old).any(): return False
                return True
            s = np.argsort(real); row = dict(r=r, k=k, kind=kind, x=x, phi=100 * phi / ref)
            for name, full in (("ms", False), ("re", True)):
                f = lambda o: next((int(p) for p in o if stable(p, full)), None); a, z = f(s), f(s[::-1])
                row[name] = [None if p is None else 100 * (real[p] / ref - 1) for p in (a, z)] + [None if p is None else [len(S) for S in P[p]] for p in (a, z)]
            rows.append(row)
    OUT.mkdir(exist_ok=True); (OUT / f"{var}_{seed}_{r}.json").write_text(json.dumps(rows, default=lambda v: v.item()))


def cheapest(var, seed, r):
    """Gap of the cheapest partition under each funding level (a fee or the harm rule leaves it at 0)."""
    N, B, ix, V, Q, V0 = load(var, seed); e = len(B); n = np.array([len(S) for S in B] + [0]); P = list(partitions(list(range(N))))
    I = np.full((len(P), N), e)
    for p, x in enumerate(P): I[p, :len(x)] = [ix[S] for S in x]
    QP = sum(Q[I[:, j]] for j in range(N)); phi = r * (DM - C0) * Q[:N, 0].sum(); out = {}
    for k in (.1, .2, .4):
        W0 = V + k * np.mean(V[:N, -1] - V0[:N]) * (n * (n - 1) / 2)[:, None] - (G - C0) * Q; c = {}
        for x in [0] + [x for kind, x in POLICIES if kind == "fund"]:
            h = h_vector(phi * (1 - x))
            if x == 1: h[0] = 0
            lev = (QP >= h - 1e-7).argmax(1); c[x] = (sum(W0[I[:, j], lev] for j in range(N)) + phi).min()
        for x in c: out[k, x] = 100 * (c[x] / c[0] - 1)
    return out


def summary():
    for var in ("base", "ten"):
        d = defaultdict(list)
        for f in sorted(OUT.glob(f"{var}_*.json")):
            c = json.loads(f.read_text()); _, s, r = f.stem.split("_"); low = cheapest(var, int(s), float(r))
            for x in c: d[x["kind"], x["x"]].append((x, next(y for y in c if y["kind"] == "none" and y["k"] == x["k"]), low[x["k"], x["x"]] if x["kind"] == "fund" else 0.))
        print(f"{var}: mean % of the cheapest cost without policy. price = change of the cheapest partition; excess = stable minus cheapest, both under the policy")
        for (kind, lv), z in d.items():
            t = f"{kind:5}{lv:5} n={len(z)}"
            for g in ("ms", "re"):
                a = np.array([(l, x[g][0] - l, x[g][1] - l, y[g][1]) for x, y, l in z if x[g][0] is not None and y[g][0] is not None])
                m = a.mean(0); t += f" | {g}: price {m[0]:5.2f} excess best {m[1]:5.2f} worst {m[2]:5.2f} (cut {100 * (1 - m[2] / m[3]):4.0f}%, max {a[:, 2].max():5.2f}, larger in {(a[:, 2] > a[:, 3] + .01).sum():3}) no stable {len(z) - len(a)}"
            print(t)


if __name__ == "__main__": summary() if sys.argv[1] == "summary" else main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]))
