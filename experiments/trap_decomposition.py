"""Where does the loss of the worst stable partition come from? Exploration on seeds already used.
Four games per cell: the spread reacts to the partition or is frozen at the spread of the cheapest partition; and
firms may only merge two blocks or split one ("ms"), or two blocks may also redivide their members in any way ("re").
Frozen spread: firms are price takers and the cost of a partition is what the firms pay.
Usage: trap_decomposition.py VARIANT SEED (VARIANT: base, high, none with 6 firms, or ten) | summary"""
import itertools, json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "experiments"), str(ROOT / "src")]
from lazy_range import C0, CAP, DM, G, PAY, T, blocks, h_vector, partitions
OUT = ROOT / "results" / "trap_decomposition"


def load(var, seed):
    N = 10 if var == "ten" else 6; B = blocks(N); V = np.zeros((len(B) + 1, T)); Q = V.copy(); V0 = np.zeros(len(B)); ix = {S: i for i, S in enumerate(B)}
    if var == "ten":
        for f in (ROOT / "results/lazy_range").glob(f"truth_N10_s{seed}_*.json"):
            for S, v0, z in json.loads(f.read_text()):
                z = np.array(z); i = ix[tuple(S)]; V[i], Q[i], V0[i] = z[:, 0], z[:, 2], v0
    else:
        for S, z in json.loads((ROOT / f"results/probe_feeding/menus_{'' if var == 'base' else var}{seed}.json").read_text())["menus"]:
            z = np.array(z); i = ix[tuple(S)]; L = z[:, 0] + G[:, None] * z[:, 1]; j = L.argmin(1); V[i], Q[i], V0[i] = L.min(1), z[j, 1], z[:, 0].min()
    return N, B, ix, V, Q, V0


def redivisions(U_, ix, empty, full):
    """Index pairs of all ways to divide the set U_ into at most two blocks."""
    out = []; first, rest = U_[0], U_[1:]
    for n in range(len(rest) + 1):
        for c in itertools.combinations(rest, n):
            A = (first, *c); Z = tuple(x for x in rest if x not in c)
            if len(A) <= CAP and len(Z) <= CAP and (full or not Z): out.append((ix[A], ix[Z] if Z else empty))
    return np.array(out, int).reshape(-1, 2)


def main(var, seed):
    N, B, ix, V, Q, V0 = load(var, seed); e = len(B); pairs = np.array([len(S) * (len(S) - 1) / 2 for S in B] + [0]); P = list(partitions(list(range(N))))
    I = np.full((len(P), N), e); 
    for p, x in enumerate(P): I[p, :len(x)] = [ix[S] for S in x]
    QP = sum(Q[I[:, j]] for j in range(N)); memo = {}
    def ways(S, full):
        if (S, full) not in memo: memo[S, full] = redivisions(S, ix, e, full)
        return memo[S, full]
    rows = []
    for r in (.05, .1, .15):
        for k in (.1, .2, .4):
            phi = r * (DM - C0) * Q[:N, 0].sum(); U = V + k * np.mean(V[:N, -1] - V0[:N]) * pairs[:, None]; h = h_vector(phi)
            lev = (QP >= h - 1e-7).argmax(1); real = sum((U - (G - C0) * Q)[I[:, j], lev] for j in range(N)) + phi; ls = int(lev[real.argmin()])
            fro = sum(U[I[:, j], ls] for j in range(N))
            def stable(p, frozen, full):
                L = ls if frozen else lev[p]; b = P[p]
                old = [((S,), ways(S, True)) for S in b if len(S) > 1] + [((A, D), ways(tuple(sorted(A + D)), full)) for A, D in itertools.combinations(b, 2) if full or len(A) + len(D) <= CAP]
                for O, W in old:
                    o = [ix[S] for S in O]
                    l = L if frozen else (QP[p] - Q[o].sum(0) + Q[W[:, 0]] + Q[W[:, 1]] >= h - 1e-7).argmax(1)
                    if ((U[W[:, 0], l] + U[W[:, 1], l]) < PAY * U[o, L].sum()).any(): return False
                return True
            row = dict(r=r, k=k, tick=ls)
            for name, frozen, full in (("react_ms", 0, 0), ("react_re", 0, 1), ("frozen_ms", 1, 0), ("frozen_re", 1, 1)):
                c = fro if frozen else real; s = np.argsort(c); f = lambda o: next((p for p in o if stable(p, frozen, bool(full))), None)
                a, z = f(s), f(s[::-1]); g = lambda p: None if p is None else 100 * (c[p] / c.min() - 1)
                row[name] = [g(a), g(z), 100 * (c.max() / c.min() - 1)]
            rows.append(row)
    OUT.mkdir(exist_ok=True); (OUT / f"{var}_{seed}.json").write_text(json.dumps(rows, indent=1, default=lambda x: x.item()))


def summary():
    for var in ("base", "high", "none", "ten"):
        z = [x for f in sorted(OUT.glob(f"{var}_*.json")) for x in json.loads(f.read_text())]
        for n in ("react_ms", "react_re", "frozen_ms", "frozen_re"):
            a = np.array([x[n] for x in z if x[n][0] is not None], float)
            print(f"{var:5} {n:10} cells {len(z)} none stable {len(z) - len(a)} | mean gap best {a[:, 0].mean():.2f}% worst {a[:, 1].mean():.2f}% (max {a[:, 1].max():.2f}%) | dearest of all {a[:, 2].mean():.2f}%")


if __name__ == "__main__": summary() if sys.argv[1] == "summary" else main(sys.argv[1], int(sys.argv[2]))
