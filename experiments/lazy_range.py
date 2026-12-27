"""Cheapest (sign +1) and dearest (sign -1) stable partition, from lazily solved block menus.

Each block of size >= 2 is solved one spread tick at a time (replayed from the truth files).
Unsolved (block, tick) pairs carry bounds on the value and on the volume slope. Partitions are
popped in order of their optimistic cost. A popped partition is dropped if some change surely
pays, certified if no change can pay and its cost is exact, and otherwise refined by one more solve.
Not counted as solves: all single firms at all ticks, and each single firm at spread 0.
Per-partition arithmetic is C++, compiled on first use into results/lazy_range and loaded with ctypes.

Usage: python3 experiments/lazy_range.py N SEED   (grid of r and k, with the exhaustive reference)
       python3 experiments/lazy_range.py N SEED noref  (k = .2 only, no exhaustive reference)
       python3 experiments/lazy_range.py test     (containment of truth values in the bounds, N=6)
"""
import ctypes, hashlib, heapq, itertools, json, os, subprocess, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src")]
from ally.instance import CONFIGS

CFG = CONFIGS["base"]; G = np.array(CFG.grid, float); C0, DM = CFG.c0, CFG.dmax; T = len(G); CAP = 4
OUT = ROOT / "results" / "lazy_range"; PAY = 1 - 2e-4
R_GRID, K_GRID = (.05, .1, .15), (.1, .2, .4)
DROP, CERT, REFINE = 0, 1, 2

CPP = r"""
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {
const double INF = std::numeric_limits<double>::infinity();
const double PAY = 1.0 - 2e-4;     // a change pays only if its new cost is below this share of the old
const double HIF = 1.0 + 1.01e-4;  // allowance for the solver gap in upper bounds
const int MAXS = 7;                // splits of a block of four firms
const int MAXT = 32, MAXB = 64, MAXC = 512;
const int DROP = 0, CERT = 1, REFINE = 2;

struct Ctx {
    int nb, T, N, np;
    double c0, phi;
    std::vector<double> G, Gd, V0, Vt, Bt, Qt, kp, h;
    std::vector<int> sizes, spl, nspl, mg, parts, plen;
    double *lo, *hi, *qlo, *qhi;
    unsigned char* solved;
};

struct Change { int nO, nN; int O[2]; int Nw[2]; };

int first_tick(const Ctx& c, const double* Q) {
    for (int l = 0; l < c.T; l++) if (Q[l] >= c.h[l] - 1e-7) return l;
    return -1;
}

// First tick where the summed volume range of blk reaches the threshold (upper and lower end).
void level_range(const Ctx& c, const int* blk, int n, int& lmin, int& lmax) {
    double ql[MAXT] = {0}, qh[MAXT] = {0};
    for (int i = 0; i < n; i++)
        for (int l = 0; l < c.T; l++) { ql[l] += c.qlo[blk[i] * c.T + l]; qh[l] += c.qhi[blk[i] * c.T + l]; }
    lmin = first_tick(c, qh); lmax = first_tick(c, ql);
}

int mid_level(const Ctx& c, const int* blk, int n) {
    double qm[MAXT] = {0};
    for (int i = 0; i < n; i++)
        for (int l = 0; l < c.T; l++) qm[l] += 0.5 * (c.qlo[blk[i] * c.T + l] + c.qhi[blk[i] * c.T + l]);
    return first_tick(c, qm);
}

// Bounds for every block, from the solved set. Blocks are stored in order of size, so splits come first.
void refresh(Ctx& c) {
    const int T = c.T;
    for (int S = 0; S < c.nb; S++) {
        if (c.sizes[S] == 1) {
            for (int t = 0; t < T; t++) {
                int k = S * T + t;
                c.lo[k] = c.hi[k] = c.Vt[k]; c.qlo[k] = c.qhi[k] = c.Qt[k];
            }
            continue;
        }
        for (int t = 0; t < T; t++) {
            int k = S * T + t;
            if (c.solved[k]) { c.lo[k] = c.hi[k] = c.Vt[k]; continue; }
            double x = c.G[t];
            // lower-bound points: (0, V0) and (solved spread, bound)
            double d1 = 0, L1 = c.V0[S], d2 = INF, L2 = 0, bmax = c.V0[S];
            bool up = false;
            double hr = INF;
            for (int s = 0; s < T; s++) {
                int ks = S * T + s;
                if (!c.solved[ks]) continue;
                double d = c.G[s], L = c.Bt[ks];
                if (d < x) { if (d > d1) { d1 = d; L1 = L; } bmax = std::max(bmax, L); }
                else if (!up || d < d2) { d2 = d; L2 = L; up = true; }
                hr = std::min(hr, c.Vt[ks] + (x - d) * c.Qt[ks]);
            }
            double lob = bmax;
            if (up) lob = std::max(lob, L1 + (L2 - L1) * (x - d1) / (d2 - d1));
            c.lo[k] = std::max(c.lo[k], lob);
            for (int j = 0; j < c.nspl[S]; j++) {
                int A = c.spl[(S * MAXS + j) * 2], B = c.spl[(S * MAXS + j) * 2 + 1];
                hr = std::min(hr, c.hi[A * T + t] + c.hi[B * T + t]);
            }
            c.hi[k] = std::min(c.hi[k], HIF * hr);
        }
        // a solver value can exceed the optimum by the gap, so slopes must use its lower bound
        auto low = [&](int k) { return c.solved[k] ? c.Bt[k] : c.lo[k]; };
        for (int t = 0; t < T; t++) {
            int k = S * T + t;
            if (c.solved[k]) { c.qlo[k] = c.qhi[k] = c.Qt[k]; continue; }
            double x = c.G[t], h = c.hi[k], ql = 0, qh = INF;
            for (int s = t + 1; s < T; s++) ql = std::max(ql, (low(S * T + s) - h) / (c.G[s] - x));
            for (int s = 0; s < t; s++) qh = std::min(qh, (h - low(S * T + s)) / (x - c.G[s]));
            qh = std::min(qh, (h - c.V0[S]) / x);
            c.qlo[k] = std::max(c.qlo[k], ql);
            c.qhi[k] = std::min(c.qhi[k], qh);
        }
    }
}

// All changes of a partition: merges of two blocks, splits of one block into two.
int changes(const Ctx& c, const int* b, int m, Change* out) {
    int n = 0;
    for (int i = 0; i < m; i++)
        for (int j = i + 1; j < m; j++) {
            int u = c.mg[b[i] * c.nb + b[j]];
            if (u >= 0) out[n++] = Change{2, 1, {b[i], b[j]}, {u, 0}};
        }
    for (int i = 0; i < m; i++)
        for (int j = 0; j < c.nspl[b[i]]; j++) {
            int A = c.spl[(b[i] * MAXS + j) * 2], B = c.spl[(b[i] * MAXS + j) * 2 + 1];
            out[n++] = Change{1, 2, {b[i], 0}, {A, B}};
        }
    return n;
}

// Blocks of the partition after a change.
int after(const int* b, int m, const Change& ch, int* pb) {
    int n = 0;
    for (int i = 0; i < m; i++) {
        bool gone = false;
        for (int j = 0; j < ch.nO; j++) gone = gone || b[i] == ch.O[j];
        if (!gone) pb[n++] = b[i];
    }
    for (int j = 0; j < ch.nN; j++) pb[n++] = ch.Nw[j];
    return n;
}

// Block with the widest real-cost range that is still unsolved at tick l.
int width_pick(const Ctx& c, const int* blk, int n, int l, double* out) {
    int bs = -1; double bw = -1;
    for (int i = 0; i < n; i++) {
        int S = blk[i], k = S * c.T + l;
        if (c.solved[k]) continue;
        double w = (c.hi[k] - c.lo[k]) + c.Gd[l] * (c.qhi[k] - c.qlo[k]);
        if (w > bw) { bw = w; bs = S; }
    }
    if (bs < 0) return -1;
    out[2] = bs; out[3] = l;
    return REFINE;
}
}  // namespace

extern "C" {

void* lz_new(int nb, int T, int N, int np, double c0, const double* G, const double* V0, const double* Vt,
             const double* Bt, const double* Qt, const int* sizes, const int* spl, const int* nspl,
             const int* mg, const int* parts, const int* plen, double* lo, double* hi, double* qlo,
             double* qhi, unsigned char* solved) {
    Ctx* c = new Ctx();
    c->nb = nb; c->T = T; c->N = N; c->np = np; c->c0 = c0; c->phi = 0;
    c->G.assign(G, G + T); c->Gd.resize(T);
    for (int t = 0; t < T; t++) c->Gd[t] = G[t] - c0;
    c->V0.assign(V0, V0 + nb); c->Vt.assign(Vt, Vt + nb * T); c->Bt.assign(Bt, Bt + nb * T);
    c->Qt.assign(Qt, Qt + nb * T);
    c->sizes.assign(sizes, sizes + nb); c->spl.assign(spl, spl + nb * MAXS * 2); c->nspl.assign(nspl, nspl + nb);
    c->mg.assign(mg, mg + nb * nb); c->parts.assign(parts, parts + (size_t)np * N); c->plen.assign(plen, plen + np);
    c->kp.assign(nb, 0.0); c->h.assign(T, 0.0);
    c->lo = lo; c->hi = hi; c->qlo = qlo; c->qhi = qhi; c->solved = solved;
    return c;
}

void lz_set_cell(void* vp, double kappa, double phi) {
    Ctx& c = *(Ctx*)vp;
    c.phi = phi;
    for (int S = 0; S < c.nb; S++) c.kp[S] = kappa * c.sizes[S] * (c.sizes[S] - 1) / 2.0;
    for (int t = 0; t < c.T; t++) c.h[t] = t == 0 ? INF : (t == c.T - 1 ? -1.0 : phi / c.Gd[t]);
}

void lz_refresh(void* vp) { refresh(*(Ctx*)vp); }

// out: [costlo, costhi, block to solve, tick to solve]. Returns DROP, CERT, REFINE or -1 on error.
int lz_eval(void* vp, int pi, double* out) {
    Ctx& c = *(Ctx*)vp;
    const int T = c.T;
    const int* b = c.parts.data() + (size_t)pi * c.N;
    int m = c.plen[pi];
    int lmin, lmax;
    level_range(c, b, m, lmin, lmax);
    if (lmin < 0 || lmax < 0) return -1;

    double costlo = INF, costhi = -INF;
    for (int l = lmin; l <= lmax; l++) {
        double sl = 0, sh = 0;
        for (int i = 0; i < m; i++) {
            int S = b[i], k = S * T + l;
            sl += c.lo[k] + c.kp[S] - c.Gd[l] * c.qhi[k];
            sh += c.hi[k] + c.kp[S] - c.Gd[l] * c.qlo[k];
        }
        costlo = std::min(costlo, sl); costhi = std::max(costhi, sh);
    }
    out[0] = costlo + c.phi; out[1] = costhi + c.phi;

    Change chs[MAXC];
    int nc = changes(c, b, m, chs);
    int l2lo[MAXC], l2hi[MAXC];
    bool unk[MAXC];
    int nunk = 0;
    for (int ci = 0; ci < nc; ci++) {
        const Change& ch = chs[ci];
        int pb[MAXB];
        int n2 = after(b, m, ch, pb);
        int a1, a2;
        level_range(c, pb, n2, a1, a2);
        if (a1 < 0 || a2 < 0) return -1;
        l2lo[ci] = a1; l2hi[ci] = a2;
        double oLo = INF, oHi = -INF, nLo = INF, nHi = -INF;
        for (int l = lmin; l <= lmax; l++) {
            double sl = 0, sh = 0;
            for (int j = 0; j < ch.nO; j++) { int S = ch.O[j], k = S * T + l; sl += c.lo[k] + c.kp[S]; sh += c.hi[k] + c.kp[S]; }
            oLo = std::min(oLo, sl); oHi = std::max(oHi, sh);
        }
        for (int l = a1; l <= a2; l++) {
            double sl = 0, sh = 0;
            for (int j = 0; j < ch.nN; j++) { int S = ch.Nw[j], k = S * T + l; sl += c.lo[k] + c.kp[S]; sh += c.hi[k] + c.kp[S]; }
            nLo = std::min(nLo, sl); nHi = std::max(nHi, sh);
        }
        if (nHi < PAY * oLo) return DROP;
        unk[ci] = !(nLo >= PAY * oHi);
        nunk += unk[ci] ? 1 : 0;
    }

    if (lmin < lmax) {  // level still open: widest volume range at the first open tick
        int bs = -1; double bw = -1;
        for (int i = 0; i < m; i++) {
            int k = b[i] * T + lmin;
            if (!c.solved[k] && c.qhi[k] - c.qlo[k] > bw) { bw = c.qhi[k] - c.qlo[k]; bs = b[i]; }
        }
        if (bs < 0) return -1;
        out[2] = bs; out[3] = lmin;
        return REFINE;
    }

    const int L = lmin;
    if (nunk == 0) {  // no change can pay
        if (out[1] - out[0] <= 1e-9 * (1 + std::fabs(out[0]))) return CERT;
        return width_pick(c, b, m, L, out);
    }

    // open change with the largest midpoint gain
    int pick = -1; double pg = -INF;
    for (int ci = 0; ci < nc; ci++) {
        if (!unk[ci]) continue;
        const Change& ch = chs[ci];
        double g = 0;
        for (int j = 0; j < ch.nO; j++) { int S = ch.O[j], k = S * T + L; g += 0.5 * (c.lo[k] + c.hi[k]) + c.kp[S]; }
        int pb[MAXB];
        int n2 = after(b, m, ch, pb);
        int lm = mid_level(c, pb, n2);
        for (int j = 0; j < ch.nN; j++) { int S = ch.Nw[j], k = S * T + lm; g -= 0.5 * (c.lo[k] + c.hi[k]) + c.kp[S]; }
        if (pick < 0 || g > pg) { pick = ci; pg = g; }
    }
    const Change& ch = chs[pick];
    int bs = -1, bl = -1; double bw = -1;
    auto consider = [&](int S, int l) {
        int k = S * T + l;
        if (c.solved[k]) return;
        double w = (c.hi[k] - c.lo[k]) + c.Gd[l] * (c.qhi[k] - c.qlo[k]);
        if (w > bw) { bw = w; bs = S; bl = l; }
    };
    for (int j = 0; j < ch.nO; j++) consider(ch.O[j], L);
    int pb[MAXB];
    int n2 = after(b, m, ch, pb);
    if (l2lo[pick] == l2hi[pick]) {
        for (int j = 0; j < ch.nN; j++) consider(ch.Nw[j], l2lo[pick]);
    } else {
        for (int i = 0; i < n2; i++) consider(pb[i], l2lo[pick]);
    }
    if (bs < 0) return -1;
    out[2] = bs; out[3] = bl;
    return REFINE;
}
}  // extern "C"
"""


def blocks(N):
    return [S for n in range(1, CAP + 1) for S in itertools.combinations(range(N), n)]


def partitions(items):
    """All partitions of items into blocks of at most CAP members; each block is a sorted tuple."""
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for k in range(CAP):
        for c in itertools.combinations(rest, k):
            left = [x for x in rest if x not in c]
            for p in partitions(left):
                yield [(first, *c)] + p


class Data:
    """Truth for N firms: arrays per (block, tick), merge and split tables, all partitions."""

    def __init__(self, N, seed):
        self.N = N; self.B = B = blocks(N); self.nb = nb = len(B)
        self.idx = idx = {S: j for j, S in enumerate(B)}
        rows = {}
        for f in sorted(OUT.glob(f"truth_N{N}_s{seed}_*.json")):
            for S, v0, tk in json.loads(f.read_text()):
                rows[tuple(S)] = (v0, tk)
        miss = [S for S in B if S not in rows]
        if miss:
            raise SystemExit(f"{len(miss)} blocks missing for N={N} seed={seed}")
        self.V0 = np.array([rows[S][0] for S in B], float)
        tk = np.array([rows[S][1] for S in B], float)
        assert tk.shape == (nb, T, 4), tk.shape
        self.Vt, self.Bt, self.Qt, self.Tm = (np.ascontiguousarray(tk[:, :, i]) for i in range(4))
        if (self.Vt - self.Bt > 1.0001e-4 * np.abs(self.Vt)).any() or (self.Bt < 0).any():
            raise SystemExit("a solve missed the 1e-4 gap or is negative: the bounds would not be valid")
        self.sizes = np.array([len(S) for S in B], np.int32)
        self.singles = np.arange(N)
        self.multi = np.flatnonzero(self.sizes >= 2)
        self.spl = np.full((nb, 7, 2), -1, np.int32); self.nspl = np.zeros(nb, np.int32)
        for j, S in enumerate(B):  # unordered two-part splits, the part with S[0] first
            for n in range(1, len(S)):
                for A in itertools.combinations(S, n):
                    if S[0] in A:
                        rest = tuple(x for x in S if x not in A)
                        self.spl[j, self.nspl[j]] = (idx[A], idx[rest]); self.nspl[j] += 1
        self.mg = np.full((nb, nb), -1, np.int32)
        for a, A in enumerate(B):
            for b, Bb in enumerate(B):
                u = tuple(sorted(set(A) | set(Bb)))
                if not set(A) & set(Bb) and len(u) <= CAP:
                    self.mg[a, b] = idx[u]
        self.P = list(partitions(list(range(N))))
        self.n_parts = len(self.P)
        self.parts = np.full((self.n_parts, N), -1, np.int32); self.plen = np.zeros(self.n_parts, np.int32)
        for p, blist in enumerate(self.P):
            ids = [idx[S] for S in blist]
            self.parts[p, :len(ids)] = ids; self.plen[p] = len(ids)

    def cell(self, r, k):
        s = self.singles
        phi = r * (DM - C0) * self.Qt[s, 0].sum()
        kappa = k * np.mean(self.Vt[s, -1] - self.V0[s])
        return float(phi), float(kappa)


def h_vector(phi):
    h = np.empty(T); h[0] = np.inf; h[1:-1] = phi / (G[1:-1] - C0); h[-1] = -1.0
    return h


def reference(D, phi, kappa):
    """Exhaustive best and worst stable partitions, straight from the definitions and exact truth."""
    idx = D.idx; pairs = D.sizes * (D.sizes - 1) / 2
    U = D.Vt + kappa * pairs[:, None]; Q = D.Qt
    real = U - (G - C0) * Q; h = h_vector(phi)

    def level(ids):
        return int(np.flatnonzero(Q[ids].sum(0) >= h - 1e-7)[0])

    def pays(P, old, new, L):
        L2 = level([idx[S] for S in P if S not in old] + [idx[S] for S in new])
        return U[[idx[S] for S in new], L2].sum() < PAY * U[[idx[S] for S in old], L].sum()

    def unstable(P, L):
        for a, b in itertools.combinations(P, 2):
            u = tuple(sorted(a + b))
            if len(u) <= CAP and pays(P, [a, b], [u], L):
                return True
        for S in P:
            for n in range(1, len(S)):
                for A in itertools.combinations(S, n):
                    if S[0] in A and pays(P, [S], [A, tuple(x for x in S if x not in A)], L):
                        return True
        return False

    best = worst = None
    for P in D.P:
        ids = [idx[S] for S in P]; L = level(ids)
        if unstable(P, L):
            continue
        cost = real[ids, L].sum() + phi
        if best is None or cost < best[0]:
            best = (float(cost), P)
        if worst is None or cost > worst[0]:
            worst = (float(cost), P)
    return best, worst


def library():
    """Compile the C++ core once into results/lazy_range (named by a hash of its source) and load it."""
    tag = hashlib.sha1(CPP.encode()).hexdigest()[:12]; so = OUT / f"_lazy_{tag}.so"
    if not so.exists():
        OUT.mkdir(parents=True, exist_ok=True)
        tmp = OUT / f"_lazy_{tag}.{os.getpid()}.so"
        subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", "-x", "c++", "-", "-o", str(tmp)],
                       input=CPP.encode(), check=True)
        os.replace(tmp, so)
    lib = ctypes.CDLL(str(so))
    lib.lz_new.restype = ctypes.c_void_p
    lib.lz_new.argtypes = [ctypes.c_int] * 4 + [ctypes.c_double] + [ctypes.c_void_p] * 16
    lib.lz_set_cell.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double]
    lib.lz_refresh.argtypes = [ctypes.c_void_p]
    lib.lz_eval.restype = ctypes.c_int
    lib.lz_eval.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p]
    return lib


class Core:
    """Bounds state shared by the searches of one truth set. Arrays are owned here; C++ works on them in place."""

    def __init__(self, D):
        self.D, self.lib = D, library(); nb = D.nb
        self.lo, self.hi, self.qlo, self.qhi = (np.zeros((nb, T)) for _ in range(4))
        self.solved = np.zeros((nb, T), np.uint8); self.out = np.zeros(4)
        p = lambda a: a.ctypes.data
        self.ctx = self.lib.lz_new(nb, T, D.N, D.n_parts, C0, p(G), p(D.V0), p(D.Vt), p(D.Bt), p(D.Qt),
                                   p(D.sizes), p(D.spl), p(D.nspl), p(D.mg), p(D.parts), p(D.plen),
                                   p(self.lo), p(self.hi), p(self.qlo), p(self.qhi), p(self.solved))

    def reset(self, phi, kappa):
        """Fresh state: only the singles are solved; their exact values are the only information."""
        self.solved[:] = 0; self.solved[self.D.singles] = 1
        self.lo[:] = -np.inf; self.hi[:] = np.inf; self.qlo[:] = 0.0; self.qhi[:] = np.inf
        self.solves, self.secs = 0, 0.0
        self.lib.lz_set_cell(self.ctx, kappa, phi); self.lib.lz_refresh(self.ctx)

    def eval(self, p):
        return self.lib.lz_eval(self.ctx, p, self.out.ctypes.data)

    def solve(self, S, t):
        if self.solved[S, t]:
            raise RuntimeError("refinement chose a solved item")
        self.solved[S, t] = 1; self.solves += 1; self.secs += float(self.D.Tm[S, t])
        self.lib.lz_refresh(self.ctx)


def search(core, sign):
    """Cheapest (sign +1) or dearest (sign -1) stable partition under the current bounds.
    Returns (cost, partition) or (None, None) when no partition is stable."""
    out = core.out
    key = (lambda: out[0]) if sign > 0 else (lambda: -out[1])
    heap = []
    for p in range(core.D.n_parts):
        if core.eval(p) != DROP:
            heap.append((float(key()), p))
    heapq.heapify(heap)
    while heap:
        k, p = heapq.heappop(heap)
        st = core.eval(p)
        if st == DROP:
            continue
        if st < 0:
            raise RuntimeError("evaluation failed")
        new = float(key())
        if new > k + 1e-12 * (1 + abs(k)):  # key got worse with tighter bounds: push back
            heapq.heappush(heap, (new, p)); continue
        if st == CERT:
            return (float(out[0] if sign > 0 else out[1]), core.D.P[p])
        core.solve(int(out[2]), int(out[3]))
        heapq.heappush(heap, (new, p))
    return None, None


def same(a, b):
    if a is None or b is None:
        return a is None and b is None
    return abs(a - b) <= 1e-9 * max(1.0, abs(b))


def fmt(x):
    return "none" if x is None else f"{x:.4f}"


def containment(N, seeds, trials=100):
    """Random solved sets: every truth value and slope must lie inside its bounds."""
    rng = np.random.default_rng(1); n_v = n_q = n_inv = n_chk = n_unsolved = 0; worst = 0.0
    for seed in seeds:
        D = Data(N, seed); core = Core(D)
        for _ in range(trials):
            core.reset(1.0, 0.0)
            mask = (rng.random((D.nb, T)) < rng.uniform(0, 1)).astype(np.uint8); mask[D.singles] = 1
            core.solved[:] = mask; core.lib.lz_refresh(core.ctx)
            m = D.multi; un = core.solved[m] == 0
            v, qq = D.Vt[m], D.Qt[m]; lo, hi = core.lo[m], core.hi[m]; ql, qh = core.qlo[m], core.qhi[m]
            s = 1 + np.abs(v)
            dv = np.maximum((lo - v) / s, (v - hi) / s); dq = np.maximum((ql - qq) / (1 + np.abs(qq)), (qq - qh) / (1 + np.abs(qq)))
            worst = max(worst, float(dv.max()), float(dq.max()))
            n_v += int((dv > 1e-9).sum()); n_q += int((dq > 1e-9).sum())
            n_inv += int(((lo > hi + 1e-9 * s) | (ql > qh + 1e-9)).sum())
            n_chk += v.size; n_unsolved += int(un.sum())
    print(f"containment N={N} seeds={list(seeds)} trials={trials}: checks {n_chk} (unsolved {n_unsolved}), "
          f"value violations {n_v}, slope violations {n_q}, inverted bounds {n_inv}, "
          f"largest relative violation {worst:.3e}")
    return dict(checks=n_chk, unsolved=n_unsolved, value_violations=n_v, slope_violations=n_q,
                inverted=n_inv, worst=worst)


def gap_case():
    """Regression: a solver value just inside the gap at the last tick must not push the true volume out of its range."""
    a = np.array([500., 500, 1000]); D = Data.__new__(Data); D.N, D.nb, D.n_parts = 2, 3, 2; D.B = blocks(2)
    D.Qt = np.repeat(a[:, None], T, 1); D.Vt = a[:, None] * (1 + G); D.Bt = D.Vt.copy(); D.V0 = a.copy(); D.Tm = np.ones((3, T))
    D.Vt[2, -1] *= 1 + .999e-4; D.sizes = np.array([1, 1, 2], np.int32); D.singles = np.arange(2); D.multi = np.array([2])
    D.spl = np.full((3, 7, 2), -1, np.int32); D.spl[2, 0] = 0, 1; D.nspl = np.array([0, 0, 1], np.int32)
    D.mg = np.full((3, 3), -1, np.int32); D.mg[0, 1] = D.mg[1, 0] = 2
    D.parts = np.array([[0, 1], [2, -1]], np.int32); D.plen = np.array([2, 1], np.int32)
    c = Core(D); c.reset(1., 0.); c.solved[2, -1] = 1; c.lib.lz_refresh(c.ctx)
    ok = bool((c.qlo[2, :-1] <= 1000 + 1e-9).all() and (c.qhi[2, :-1] >= 1000 - 1e-9).all()); print("solver-gap case", "ok" if ok else "FAILS")
    return ok


def main(N, seed, ref=True, ks=K_GRID):
    t_start = time.perf_counter()
    D = Data(N, seed); core = Core(D)
    multi_total = len(D.multi) * T; sec_total = float(D.Tm[D.multi].sum())
    print(f"N={N} seed={seed} blocks={D.nb} partitions={D.n_parts} solvable items={multi_total}", flush=True)
    cells = []; mism = 0
    for r in R_GRID:
        for k in ks:
            phi, kappa = D.cell(r, k)
            t0 = time.perf_counter(); (ref_b, ref_w) = reference(D, phi, kappa) if ref else (None, None); tref = time.perf_counter() - t0
            rb, rw = (None if ref_b is None else ref_b[0]), (None if ref_w is None else ref_w[0])
            res = {}
            core.reset(phi, kappa); t0 = time.perf_counter(); vb, Pb = search(core, 1)
            res["best"] = dict(value=vb, solves=core.solves, secs=core.secs, time=time.perf_counter() - t0)
            core.reset(phi, kappa); t0 = time.perf_counter(); vw, Pw = search(core, -1)
            res["worst"] = dict(value=vw, solves=core.solves, secs=core.secs, time=time.perf_counter() - t0)
            core.reset(phi, kappa); t0 = time.perf_counter(); vb2, _ = search(core, 1); vw2, _ = search(core, -1)
            res["both"] = dict(best=vb2, worst=vw2, solves=core.solves, secs=core.secs, time=time.perf_counter() - t0)
            eb, ew, eb2, ew2 = same(vb, rb), same(vw, rw), same(vb2, rb), same(vw2, rw)
            if not ref: eb = ew = None; eb2, ew2 = same(vb, vb2), same(vw, vw2)
            mism += (ref and not (eb and ew)) + (not (eb2 and ew2))
            sp = lambda d: 100.0 * d["solves"] / multi_total
            ss = lambda d: 100.0 * d["secs"] / sec_total
            print(f"r={r} k={k} | best lazy {fmt(vb)} ref {fmt(rb)} {'EQ' if eb else 'unchecked' if eb is None else 'MISMATCH'}"
                  f" | worst lazy {fmt(vw)} ref {fmt(rw)} {'EQ' if ew else 'unchecked' if ew is None else 'MISMATCH'}"
                  f" | both-run {'EQ' if (eb2 and ew2) else 'MISMATCH'}"
                  f" | solves % best {sp(res['best']):.2f} worst {sp(res['worst']):.2f} both {sp(res['both']):.2f}"
                  f" | solve secs % best {ss(res['best']):.2f} worst {ss(res['worst']):.2f} both {ss(res['both']):.2f}"
                  f" | time best {res['best']['time']:.1f}s worst {res['worst']['time']:.1f}s"
                  f" both {res['both']['time']:.1f}s ref {tref:.1f}s", flush=True)
            cells.append(dict(r=r, k=k, phi=phi, kappa=kappa, ref_best=rb, ref_worst=rw,
                              lazy_best=vb, lazy_worst=vw, both_best=vb2, both_worst=vw2,
                              best_partition=None if Pb is None else [list(S) for S in Pb],
                              worst_partition=None if Pw is None else [list(S) for S in Pw],
                              eq=[eb, ew, eb2, ew2], pct_solves={k2: sp(v) for k2, v in res.items()},
                              pct_secs={k2: ss(v) for k2, v in res.items()}, detail=res))
    summary = dict(N=N, seed=seed, items=multi_total, mismatches=mism, cells=cells,
                   wall_seconds=time.perf_counter() - t_start)
    (OUT / f"summary_N{N}_s{seed}.json").write_text(json.dumps(summary, indent=1, default=float))
    print(f"N={N} seed={seed} mismatches {mism} wall {summary['wall_seconds']:.1f}s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "test":
        z = containment(6, [0, 1, 2, 3]); ok = gap_case()
        sys.exit(not ok or z["value_violations"] + z["slope_violations"] + z["inverted"] > 0)
    elif sys.argv[3:] == ["noref"]:
        main(int(sys.argv[1]), int(sys.argv[2]), False, (.2,))
    else:
        main(int(sys.argv[1]), int(sys.argv[2]))
