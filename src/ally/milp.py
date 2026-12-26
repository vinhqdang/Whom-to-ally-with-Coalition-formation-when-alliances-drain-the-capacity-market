"""Coalition model: facility-location MILP (protocol section 1) and a big-M
inventory form used only for testing.

Each solve builds a fresh HiGHS model. This keeps every result independent of
the solve history, which the checkpoint/resume test relies on. The LP
relaxation is therefore not warm-started across deltas.
"""
from __future__ import annotations

import time

import numpy as np
import scipy.sparse as sp
import highspy
from scipy.optimize import Bounds, LinearConstraint
from scipy.optimize import milp as scipy_milp

from .instance import Instance

STATUS_OPTIMAL = highspy.HighsModelStatus.kOptimal


class CoalitionModel:
    """Facility-location form of the coalition problem for coalition S.

    Columns: y[a,s] setup (binary), q[a,s,t,w] fraction of demand (a,t,w)
    produced in period s, u[a,t,w] fraction of demand left unmet at T,
    P[t,w], N[t,w] net-purchase hours (cost depends on delta).
    Rows: cover, link q<=y, hours P-N >= sum_a(q d + tau y - K).
    """

    def __init__(self, inst: Instance, S, mip_gap: float | None = None,
                 time_limit: float | None = None):
        cfg = inst.cfg
        self.S = tuple(sorted(int(i) for i in S))
        idx = list(self.S)
        n, T, W = len(idx), inst.T, inst.W
        self.n, self.T, self.W = n, T, W
        self.lam = cfg.lam
        self.mip_gap = cfg.mip_gap if mip_gap is None else mip_gap
        self.time_limit = cfg.time_limit if time_limit is None else time_limit
        p = 1.0 / W
        self.p = p

        s = np.arange(T)[:, None]
        t = np.arange(T)[None, :]
        c = np.where(t >= s, cfg.h * (t - s), cfg.b * (s - t)) + cfg.v  # c[s,t]
        cu = cfg.b * (T - 1 - np.arange(T)) + cfg.bT                      # unmet at t
        D = inst.D[idx]
        tau = inst.tau[idx]
        K_S = float(inst.K[idx].sum())

        ny, nq, nu, nP = n * T, n * T * T * W, n * T * W, T * W
        self.ny = ny
        self.oP = ny + nq + nu
        self.oN = self.oP + nP
        nv = self.oN + nP
        self.nv, self.nrow = nv, nu + nq + nP

        cost = np.zeros(nv)
        cost[:ny] = np.repeat(inst.f[idx], T)
        cost[ny:ny + nq] = (c[None, :, :, None] * D[:, None, :, :] * p).ravel()
        cost[ny + nq:self.oP] = (cu[None, :, None] * D * p).ravel()
        self.cost0 = cost

        qidx = ny + np.arange(nq).reshape(n, T, T, W)   # [a,s,t,w]
        uidx = ny + nq + np.arange(nu).reshape(n, T, W)  # [a,t,w]
        yidx = np.arange(ny).reshape(n, T)               # [a,s]
        Pidx = self.oP + np.arange(nP).reshape(T, W)     # [s,w]
        Nidx = self.oN + np.arange(nP).reshape(T, W)
        rcov = np.arange(nu).reshape(n, T, W)
        rlink = nu + np.arange(nq).reshape(n, T, T, W)
        rhr = nu + nq + np.arange(nP).reshape(T, W)

        R, C, V = [], [], []
        # cover: sum_s q[a,s,t,w] + u[a,t,w] = 1
        R.append(np.broadcast_to(rcov[:, None, :, :], qidx.shape).ravel())
        C.append(qidx.ravel()); V.append(np.ones(nq))
        R.append(rcov.ravel()); C.append(uidx.ravel()); V.append(np.ones(nu))
        # link: q[a,s,t,w] - y[a,s] <= 0
        R.append(rlink.ravel()); C.append(qidx.ravel()); V.append(np.ones(nq))
        R.append(rlink.ravel())
        C.append(np.broadcast_to(yidx[:, :, None, None], qidx.shape).ravel())
        V.append(-np.ones(nq))
        # hours: P - N - sum_a sum_t D q - sum_a tau y >= -K_S
        R.append(rhr.ravel()); C.append(Pidx.ravel()); V.append(np.ones(nP))
        R.append(rhr.ravel()); C.append(Nidx.ravel()); V.append(-np.ones(nP))
        R.append(np.broadcast_to(rhr[None, :, None, :], qidx.shape).ravel())
        C.append(qidx.ravel())
        V.append(-np.broadcast_to(D[:, None, :, :], qidx.shape).ravel())
        R.append(np.broadcast_to(rhr[None, :, :], (n, T, W)).ravel())
        C.append(np.broadcast_to(yidx[:, :, None], (n, T, W)).ravel())
        V.append(-np.broadcast_to(tau[:, None, None], (n, T, W)).ravel())

        A = sp.csc_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))),
                          shape=(self.nrow, nv))
        A.sum_duplicates()
        self.A = A
        self.lo = np.r_[np.ones(nu), np.full(nq, -np.inf), np.full(nP, -K_S)]
        self.hi = np.r_[np.ones(nu), np.zeros(nq), np.full(nP, np.inf)]
        self.ub = np.full(nv, np.inf)
        self.ub[:ny] = 1.0

    # ------------------------------------------------------------------
    def _lp(self, delta: float, integer: bool) -> highspy.HighsLp:
        nv, ny = self.nv, self.ny
        nP = self.T * self.W
        cost = self.cost0.copy()
        cost[self.oP:self.oP + nP] = self.p * (self.lam + delta)
        cost[self.oN:self.oN + nP] = -self.p * (self.lam - delta)
        lp = highspy.HighsLp()
        lp.num_col_ = nv
        lp.num_row_ = self.nrow
        lp.col_cost_ = cost
        lp.col_lower_ = np.zeros(nv)
        lp.col_upper_ = self.ub
        lp.row_lower_ = self.lo
        lp.row_upper_ = self.hi
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_ = self.A.indptr
        lp.a_matrix_.index_ = self.A.indices
        lp.a_matrix_.value_ = self.A.data
        if integer:
            lp.integrality_ = ([highspy.HighsVarType.kInteger] * ny
                               + [highspy.HighsVarType.kContinuous] * (nv - ny))
        return lp

    def lp(self, delta: float) -> float:
        """LP relaxation value at delta."""
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.passModel(self._lp(delta, integer=False))
        h.run()
        if h.getModelStatus() != STATUS_OPTIMAL:
            return -np.inf  # no valid bound
        return float(h.getInfo().objective_function_value)

    def solve(self, delta: float) -> dict:
        """MILP at delta. Returns value (incumbent), bound (dual bound), C, Q
        with value = C + delta*Q, Q = E sum_t |Z_t| recomputed from the
        solution, plus status, gap and time."""
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("mip_rel_gap", float(self.mip_gap))
        h.setOptionValue("time_limit", float(self.time_limit))
        h.passModel(self._lp(delta, integer=True))
        t0 = time.perf_counter()
        h.run()
        dt = time.perf_counter() - t0
        info = h.getInfo()
        status = h.getModelStatus()
        if not np.isfinite(info.objective_function_value) or info.primal_solution_status != 2:
            raise RuntimeError(f"no feasible solution for {self.S} at {delta}: {status}")
        x = np.asarray(h.getSolution().col_value, dtype=float)
        T, W, p = self.T, self.W, self.p
        nP = T * W
        P = x[self.oP:self.oP + nP].reshape(T, W)
        N = x[self.oN:self.oN + nP].reshape(T, W)
        Q = float(p * np.abs(P - N).sum())
        value = float(info.objective_function_value)
        return dict(
            S=list(self.S),
            value=value,
            bound=float(info.mip_dual_bound),
            C=value - delta * Q,
            Q=Q,
            y=np.rint(x[:self.ny]).astype(int).tolist(),
            hours=(P - N).round(9).tolist(),
            status=h.modelStatusToString(status),
            optimal=bool(status == STATUS_OPTIMAL),
            gap=float(info.mip_gap),
            nodes=int(info.mip_node_count),
            time=dt,
        )


def solve_inventory_form(inst: Instance, S, delta: float, return_z: bool = False,
                         mip_gap: float = 1e-7, time_limit: float = 120.0):
    """Big-M inventory form with backlog B (test oracle for CoalitionModel).

    Returns the optimal value, and z[a,t,w] = x + tau*y - K per plant if
    return_z is set.
    """
    cfg = inst.cfg
    idx = list(S)
    n, T, W = len(idx), inst.T, inst.W
    p = 1.0 / W
    D = inst.D[idx]
    tau = inst.tau[idx]
    K = inst.K[idx]
    f = inst.f[idx]
    M = D.sum(axis=1)  # (n, W) total scenario demand per plant
    per = 3 * n * T + 2 * T
    ny = n * T
    nv = ny + per * W
    c = np.zeros(nv)
    ub = np.full(nv, np.inf)
    ub[:ny] = 1.0
    for a in range(n):
        c[a * T:(a + 1) * T] = f[a]
    rows, cols, vals, lo, hi = [], [], [], [], []
    r = 0

    def add(entries, l, h_):
        nonlocal r
        for col, val in entries:
            rows.append(r); cols.append(col); vals.append(val)
        lo.append(l); hi.append(h_)
        r += 1

    for w in range(W):
        o = ny + w * per
        X = lambda a, t: o + a * T + t
        I = lambda a, t: o + n * T + a * T + t
        B = lambda a, t: o + 2 * n * T + a * T + t
        for a in range(n):
            for t in range(T):
                c[X(a, t)] = p * cfg.v
                c[I(a, t)] = p * cfg.h
                c[B(a, t)] = p * (cfg.bT if t == T - 1 else cfg.b)
                e = [(I(a, t), 1.0), (B(a, t), -1.0), (X(a, t), -1.0)]
                if t:
                    e += [(I(a, t - 1), -1.0), (B(a, t - 1), 1.0)]
                add(e, -D[a, t, w], -D[a, t, w])
                add([(X(a, t), 1.0), (a * T + t, -M[a, w])], -np.inf, 0.0)
        for t in range(T):
            P = o + 3 * n * T + t
            Nn = P + T
            c[P] = p * (cfg.lam + delta)
            c[Nn] = -p * (cfg.lam - delta)
            e = [(P, 1.0), (Nn, -1.0)] + [(X(a, t), -1.0) for a in range(n)]
            e += [(a * T + t, -tau[a]) for a in range(n)]
            add(e, -float(K.sum()), np.inf)
    A = sp.csr_matrix((vals, (rows, cols)), shape=(r, nv))
    integ = np.zeros(nv)
    integ[:ny] = 1
    res = scipy_milp(c, constraints=LinearConstraint(A, lo, hi), bounds=Bounds(0, ub),
                     integrality=integ, options=dict(mip_rel_gap=mip_gap,
                                                     time_limit=time_limit))
    if not return_z:
        return float(res.fun)
    x = res.x
    z = np.zeros((n, T, W))
    for w in range(W):
        o = ny + w * per
        for a in range(n):
            for t in range(T):
                z[a, t, w] = x[o + a * T + t] + tau[a] * round(x[a * T + t]) - K[a]
    return float(res.fun), z
