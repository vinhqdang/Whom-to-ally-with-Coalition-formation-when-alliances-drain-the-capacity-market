// Exact branch-and-bound for the coalition problem V_S(delta).
//
// Bound: delta*|Z| >= g*Z for |g| <= delta. For fixed g[s][w] the problem splits
// into plants, and each plant is solved by enumerating its 2^T setup patterns.
// Every g gives a valid lower bound, also for each single pattern, so patterns
// are fixed out by their own bound.
// Fixed setups: each scenario is a small transportation problem with convex
// period cost delta*|load - R|, solved exactly by successive shortest paths.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <vector>
using std::vector;
typedef uint64_t u64;
static const double INF = 1e100;

struct Problem {
  int n, T, W, P;
  const double *D, *tau, *K, *f, *c, *cu;  // D[n][T][W], c[s][t], cu[t]
  double lam, del, Ktot;
};

struct Solver {
  Problem p;
  int G, L;
  double cutoff, ub = INF, ubQ = 0, gap;
  vector<int> best;
  vector<double> val, M, cg;
  std::map<vector<int>, double> seen;
  long nodes = 0, evals = 0, iters = 0;
  std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  double limit;
  bool timeout = false;
  double minPruned = INF;  // smallest bound among discarded nodes

  Solver(const Problem &q, double gap_, double lim) : p(q), gap(gap_), limit(lim) {
    G = p.T * p.W; L = p.T * p.W;
    val.resize(p.n * p.P); M.resize((size_t)p.P * L); cg.resize((size_t)p.T * L);
  }
  double elapsed() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  }

  // Exact recourse cost for fixed setup patterns; also E sum |Z|.
  double recourse(const vector<int> &Y, double &Qout) {
    const int T = p.T, W = p.W, n = p.n;
    double total = 0, Q = 0;
    double R[16];
    for (int s = 0; s < T; s++) {
      R[s] = p.Ktot;
      for (int a = 0; a < n; a++) if (Y[a] >> s & 1) R[s] -= p.tau[a];
    }
    for (int a = 0; a < n; a++) total += p.f[a] * __builtin_popcount(Y[a]);
    const int J = n * T;
    vector<double> x(J * T);  // hours of demand j produced in s
    for (int w = 0; w < W; w++) {
      std::fill(x.begin(), x.end(), 0.0);
      double load[16] = {0};
      double cost = 0;
      for (int j = 0; j < J; j++) {
        const int a = j / T, t = j % T;
        double rem = p.D[(a * T + t) * W + w];
        const double unmet = p.cu[t];
        while (rem > 1e-9) {
          // Cheapest way to place one more hour: Bellman-Ford over periods.
          double dist[16]; int prev[16], via[16];
          for (int s = 0; s < T; s++) {
            dist[s] = (Y[a] >> s & 1) ? p.c[s * T + t] + p.lam : INF;
            prev[s] = -1; via[s] = j;
          }
          double mv[16][16]; int who[16][16];
          for (int s = 0; s < T; s++) for (int r = 0; r < T; r++) {
            mv[s][r] = INF; who[s][r] = -1;
          }
          for (int i = 0; i <= j; i++) {
            const int b = i / T, ti = i % T;
            for (int s = 0; s < T; s++) if (x[i * T + s] > 1e-9)
              for (int r = 0; r < T; r++) if (r != s && (Y[b] >> r & 1)) {
                double d = p.c[r * T + ti] - p.c[s * T + ti];
                if (d < mv[s][r]) { mv[s][r] = d; who[s][r] = i; }
              }
          }
          for (int k = 0; k < T; k++) {
            bool ch = false;
            for (int s = 0; s < T; s++) if (dist[s] < INF)
              for (int r = 0; r < T; r++) if (mv[s][r] < INF && dist[s] + mv[s][r] < dist[r] - 1e-10) {
                dist[r] = dist[s] + mv[s][r]; prev[r] = s; via[r] = who[s][r]; ch = true;
              }
            if (!ch) break;
          }
          int e = -1; double bd = INF;
          for (int s = 0; s < T; s++) if (dist[s] < INF) {
            double d = dist[s] + (load[s] < R[s] - 1e-9 ? -p.del : p.del);
            if (d < bd - 1e-12) { bd = d; e = s; }
          }
          if (e < 0 || unmet < bd) { cost += unmet * rem; break; }
          double q = rem;
          if (load[e] < R[e] - 1e-9) q = std::min(q, R[e] - load[e]);
          for (int r = e; prev[r] >= 0; r = prev[r]) q = std::min(q, x[via[r] * T + prev[r]]);
          int r = e;
          while (prev[r] >= 0) { x[via[r] * T + r] += q; x[via[r] * T + prev[r]] -= q; r = prev[r]; }
          x[j * T + r] += q;
          load[e] += q; rem -= q;
        }
      }
      for (int j = 0; j < J; j++) for (int s = 0; s < T; s++)
        cost += x[j * T + s] * p.c[s * T + j % T];
      for (int s = 0; s < T; s++) {
        double Z = load[s] - R[s];
        cost += p.lam * Z + p.del * std::fabs(Z);
        Q += std::fabs(Z) / W;
      }
      total += cost / W;
    }
    Qout = Q;
    return total;
  }

  double tryY(const vector<int> &Y) {
    auto it = seen.find(Y);
    if (it != seen.end()) return it->second;
    double Q, v = recourse(Y, Q);
    evals++;
    seen[Y] = v;
    if (v < ub) { ub = v; ubQ = Q; best = Y; cutoff = ub - gap * std::fabs(ub); }
    return v;
  }

  void localSearch() {
    bool imp = true;
    while (imp) {
      imp = false;
      vector<int> base = best;
      double u0 = ub;
      for (int a = 0; a < p.n; a++) for (int s = 0; s < p.T; s++) {
        vector<int> Y = base; Y[a] ^= 1 << s; tryY(Y);
        for (int r = 0; r < s; r++) if ((base[a] >> s & 1) != (base[a] >> r & 1)) {
          vector<int> X = Y; X[a] ^= 1 << r; tryY(X);
        }
      }
      if (ub < u0 - 1e-9) imp = true;
    }
  }

  // Pattern values of plant a at prices g. Fills val[a][*].
  void patterns(int a, const double *g) {
    const int T = p.T, W = p.W;
    const double iw = 1.0 / W;
    const double *Da = p.D + (size_t)a * L;
    double sp[16], kc = 0;
    for (int s = 0; s < T; s++) {
      double z = 0;
      for (int w = 0; w < W; w++) z += p.lam + g[s * W + w];
      sp[s] = p.f[a] + p.tau[a] * z * iw; kc += p.K[a] * z * iw;
    }
    double *v = &val[a * p.P];
    double m0 = 0;
    for (int t = 0; t < T; t++) for (int w = 0; w < W; w++) {
      M[t * W + w] = p.cu[t]; m0 += p.cu[t] * Da[t * W + w];
    }
    v[0] = m0 * iw - kc;
    for (int Y = 1; Y < p.P; Y++) {
      const int s = __builtin_ctz(Y);
      const double *A = &M[(size_t)(Y & (Y - 1)) * L], *C = &cg[(size_t)s * L];
      double *B = &M[(size_t)Y * L];
      double acc = 0;
      for (int k = 0; k < L; k++) {
        double m = A[k] < C[k] ? A[k] : C[k];
        B[k] = m; acc += m * Da[k];
      }
      double fx = 0;
      for (int q = 0; q < T; q++) if (Y >> q & 1) fx += sp[q];
      v[Y] = acc * iw + fx - kc;
    }
  }

  // Adds the net purchase Z of plant a under pattern Y at prices g.
  void netload(int a, int Y, double *z) {
    const int T = p.T, W = p.W;
    for (int s = 0; s < T; s++) {
      double k = ((Y >> s & 1) ? p.tau[a] : 0) - p.K[a];
      for (int w = 0; w < W; w++) z[s * W + w] += k;
    }
    for (int t = 0; t < T; t++) for (int w = 0; w < W; w++) {
      int e = -1; double b = p.cu[t];
      for (int s = 0; s < T; s++) if (Y >> s & 1) {
        double d = cg[(size_t)s * L + t * W + w];
        if (d < b) { b = d; e = s; }
      }
      if (e >= 0) z[e * W + w] += p.D[((size_t)a * T + t) * W + w];
    }
  }

  struct Node { vector<u64> mask; vector<double> g; double lb; };

  // Improves the bound of a node; fixes patterns out. frac: averaged setups.
  void bound(Node &nd, int maxit, double theta, vector<double> &frac) {
    const int n = p.n, T = p.T, W = p.W;
    vector<double> g = nd.g, z(G), dir(G, 0.0);
    double lbest = -INF;
    vector<double> gb = g;
    int stall = 0;
    double wt = 0;
    frac.assign(n * T, 0.0);
    vector<int> Y(n);
    for (int it = 0; it < maxit; it++) {
      iters++;
      for (int s = 0; s < T; s++) for (int t = 0; t < T; t++) for (int w = 0; w < W; w++)
        cg[(size_t)s * L + t * W + w] = p.c[s * T + t] + p.lam + g[s * W + w];
      double l = 0;
      double mn[16];
      std::fill(z.begin(), z.end(), 0.0);
      for (int a = 0; a < n; a++) {
        patterns(a, g.data());
        mn[a] = INF;
        for (u64 m = nd.mask[a]; m; m &= m - 1) {
          int q = __builtin_ctzll(m);
          if (val[a * p.P + q] < mn[a]) { mn[a] = val[a * p.P + q]; Y[a] = q; }
        }
        l += mn[a];
        netload(a, Y[a], z.data());
      }
      if (it % 15 == 0) tryY(Y);
      if (l > lbest) { if (l > lbest + 1e-5 * std::fabs(l)) stall = 0; else stall++; lbest = l; gb = g; }
      else stall++;
      nd.lb = std::max(nd.lb, l);
      if (nd.lb >= cutoff) return;
      for (int a = 0; a < n; a++)
        for (u64 m = nd.mask[a]; m; m &= m - 1) {
          int q = __builtin_ctzll(m);
          double b = l - mn[a] + val[a * p.P + q];
          if (b >= cutoff) { nd.mask[a] &= ~(1ull << q); minPruned = std::min(minPruned, b); }
        }
      for (int a = 0; a < n; a++) if (!nd.mask[a]) { nd.lb = std::max(nd.lb, cutoff); return; }
      double w8 = 1.0 + it; wt += w8;
      for (int a = 0; a < n; a++) for (int s = 0; s < T; s++) if (Y[a] >> s & 1) frac[a * T + s] += w8;
      if (stall >= 6) { theta *= 0.6; stall = 0; g = gb; std::fill(dir.begin(), dir.end(), 0.0); if (theta < 0.02) break; }
      // Deflected subgradient, without components that leave the box.
      double nn = 0;
      for (int k = 0; k < G; k++) {
        dir[k] = z[k] + 0.7 * dir[k];
        if ((g[k] >= p.del && dir[k] > 0) || (g[k] <= -p.del && dir[k] < 0)) dir[k] = 0;
        nn += dir[k] * dir[k];
      }
      if (nn < 1e-12) break;
      double st = theta * (ub - l) / nn;
      for (int k = 0; k < G; k++) g[k] = std::min(p.del, std::max(-p.del, g[k] + st * dir[k]));
    }
    for (double &q : frac) q /= wt;
    nd.g = gb;
  }

  void run() {
    vector<Node> st;
    Node r; r.mask.assign(p.n, p.P == 64 ? ~0ull : (1ull << p.P) - 1); r.g.assign(G, 0.0); r.lb = -INF;
    { vector<int> Y(p.n, p.P - 1); tryY(Y); }
    vector<double> fr;
    bound(r, 150, 1.0, fr);
    localSearch();
    if (r.lb < cutoff) bound(r, 250, 0.5, fr);
    st.push_back(r);
    while (!st.empty()) {
      Node nd = st.back(); st.pop_back();
      if (nd.lb >= cutoff) { minPruned = std::min(minPruned, nd.lb); continue; }
      if (elapsed() > limit) { timeout = true; minPruned = std::min(minPruned, nd.lb); continue; }
      nodes++;
      if (nodes > 1) bound(nd, 200, 1.0, fr);
      else if (nd.lb < cutoff) { bound(nd, 30, 0.2, fr); }
      if (nd.lb >= cutoff) { minPruned = std::min(minPruned, nd.lb); continue; }
      double combos = 1;
      for (u64 m : nd.mask) combos *= __builtin_popcountll(m);
      if (combos <= 24) {  // finish exactly
        vector<vector<int>> opt(p.n);
        for (int a = 0; a < p.n; a++) for (u64 m = nd.mask[a]; m; m &= m - 1) opt[a].push_back(__builtin_ctzll(m));
        vector<size_t> ix(p.n, 0);
        while (true) {
          vector<int> Y(p.n);
          for (int a = 0; a < p.n; a++) Y[a] = opt[a][ix[a]];
          tryY(Y);
          int a = 0;
          while (a < p.n && ++ix[a] == opt[a].size()) ix[a++] = 0;
          if (a == p.n) break;
        }
        continue;
      }
      // Branch on the setup closest to 1/2 that still splits the patterns.
      int ba = -1, bs = -1; double bv = INF;
      for (int a = 0; a < p.n; a++) for (int s = 0; s < p.T; s++) {
        int on = 0, all = __builtin_popcountll(nd.mask[a]);
        for (u64 m = nd.mask[a]; m; m &= m - 1) on += __builtin_ctzll(m) >> s & 1;
        if (on == 0 || on == all) continue;
        double v = std::fabs(fr[a * p.T + s] - 0.5);
        if (v < bv) { bv = v; ba = a; bs = s; }
      }
      bool up = fr[ba * p.T + bs] > 0.5;
      for (int k = 0; k < 2; k++) {  // preferred child is popped first
        bool one = (k == 1) == up;
        Node ch = nd; u64 m2 = 0;
        for (u64 m = nd.mask[ba]; m; m &= m - 1) {
          int q = __builtin_ctzll(m);
          if (((q >> bs) & 1) == (one ? 1 : 0)) m2 |= 1ull << q;
        }
        ch.mask[ba] = m2; st.push_back(ch);
      }
    }
  }
};

extern "C" int ally_solve(int n, int T, int W, const double *D, const double *tau, const double *K,
                          const double *f, const double *c, const double *cu, double lam, double del,
                          double gap, double limit, const int *start, int nstart,
                          double *out, int *y) {
  if (T > 6 || n > 15) return -1;
  Problem p{n, T, W, 1 << T, D, tau, K, f, c, cu, lam, del, 0};
  for (int a = 0; a < n; a++) p.Ktot += K[a];
  Solver s(p, gap, limit);
  for (int k = 0; k < nstart; k++) s.tryY(vector<int>(start + k * n, start + (k + 1) * n));
  s.run();
  out[0] = s.ub; out[1] = std::min(s.ub, s.minPruned); out[2] = s.ubQ;
  out[3] = (double)s.nodes; out[4] = (double)s.evals; out[5] = s.elapsed();
  for (int a = 0; a < n; a++) y[a] = s.best[a];
  return s.timeout ? 1 : 0;
}
