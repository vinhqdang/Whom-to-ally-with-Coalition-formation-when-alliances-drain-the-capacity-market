"""Cached value oracle for coalition and single-plant problems.

exact[(S, d)]: MILP solution (value, bound, C, Q, ...). Every solution is a
line C + d*Q that bounds V_S from above at all d (the pool).
lb(S, d): valid lower bound on V_S(d) from the LP relaxation, the MIP dual
bound at d, monotonicity (V_S is nondecreasing in d since Q >= 0) and the
concavity chord between solved neighbours, with V_S(0) = sum_i V_i(0) as a
free anchor at 0.
"""
from __future__ import annotations

from collections import defaultdict

import numpy as np

from .instance import Instance
from .bnb import solve_bnb
from .milp import CoalitionModel


class Oracle:
    def __init__(self, inst: Instance, cap: int = 4):
        self.inst = inst
        self.cfg = inst.cfg
        self.cap = cap
        self._models: dict = {}
        self.exact: dict = {}          # (S, d) -> solution dict
        self.solved_at = defaultdict(set)   # S -> deltas solved
        self.lp_cache: dict = {}       # (S, d) -> LP value
        self.single_lines: dict = {}   # i -> list of (C, Q) from the recursion
        self.n_milp = 0
        self.n_milp_single = 0
        self.n_milp_coal = 0
        self.n_nonoptimal = 0
        self.max_gap = 0.0
        self.milp_time = 0.0
        self.n_lp = 0

    # ----- exact MILP values ------------------------------------------
    def model(self, S) -> CoalitionModel:
        key = tuple(sorted(S))
        if key not in self._models:
            self._models[key] = CoalitionModel(self.inst, key)
        return self._models[key]

    def solve(self, S, d: float) -> dict:
        key = (tuple(sorted(S)), float(d))
        if key not in self.exact:
            starts = [self.exact[(key[0], x)]["y"] for x in sorted(self.solved_at[key[0]])]
            sol = solve_bnb(self.inst, key[0], float(d), starts=starts)
            self.exact[key] = sol
            self.solved_at[key[0]].add(key[1])
            self.n_milp += 1
            if len(key[0]) == 1:
                self.n_milp_single += 1
            else:
                self.n_milp_coal += 1
            if not sol["optimal"]:
                self.n_nonoptimal += 1
            self.max_gap = max(self.max_gap, sol["gap"])
            self.milp_time += sol["time"]
        return self.exact[key]

    def value(self, S, d: float) -> float:
        return self.solve(S, d)["value"]

    def lp(self, S, d: float) -> float:
        key = (tuple(sorted(S)), float(d))
        if key not in self.lp_cache:
            self.lp_cache[key] = self.model(S).lp(float(d))
            self.n_lp += 1
        return self.lp_cache[key]

    # ----- lower bounds ------------------------------------------------
    def lb(self, S, d: float, use_lp: bool = True) -> float:
        """Lower bound on V_S(d) from cached information (and the LP if asked)."""
        key = tuple(sorted(S))
        d = float(d)
        best = -np.inf
        if (key, d) in self.exact:
            return float(self.exact[(key, d)]["bound"])
        solved = [(dd, self.exact[(key, dd)]["bound"]) for dd in sorted(self.solved_at[key])]
        if len(key) > 1 and all(((i,), 0.0) in self.exact for i in key):
            # Prop. 1: V_S(0) = sum_i V_i(0)
            solved.insert(0, (0.0, sum(self.exact[((i,), 0.0)]["bound"] for i in key)))
        lo = [r for r in solved if r[0] < d]
        hi = [r for r in solved if r[0] > d]
        if lo:
            best = max(b for _, b in lo)  # V_S is nondecreasing in d
        if lo and hi:
            (a, la), (b, lb_) = lo[-1], hi[0]
            chord = la + (lb_ - la) * (d - a) / (b - a)
            best = max(best, chord)
        if use_lp:
            best = max(best, self.lp(key, d))
        return float(best)

    # ----- single plants -------------------------------------------------
    def single_envelope_lines(self, i: int) -> list:
        """Exact lower envelope of V_i on [c0, dmax] by recursive intersection."""
        if i in self.single_lines:
            return self.single_lines[i]
        cfg = self.cfg
        a, b = cfg.c0, cfg.dmax
        la_sol, lb_sol = self.solve((i,), a), self.solve((i,), b)
        lines = {(la_sol["C"], la_sol["Q"]), (lb_sol["C"], lb_sol["Q"])}
        tol_rel, min_len = 2e-4, 0.005

        def rec(l1, l2, lo, hi):
            C1, Q1 = l1
            C2, Q2 = l2
            if abs(Q1 - Q2) < 1e-12:
                return
            x = (C2 - C1) / (Q1 - Q2)
            if x <= lo or x >= hi or hi - lo < min_len:
                return
            sol = self.solve((i,), x)
            pred = C1 + x * Q1
            if abs(sol["value"] - pred) <= tol_rel * max(1.0, abs(pred)):
                return
            lx = (sol["C"], sol["Q"])
            lines.add(lx)
            rec(l1, lx, lo, x)
            rec(lx, l2, x, hi)

        rec((la_sol["C"], la_sol["Q"]), (lb_sol["C"], lb_sol["Q"]), a, b)
        out = sorted(lines)
        self.single_lines[i] = out
        return out

    def single_envelope_eval(self, i: int, ds) -> tuple:
        """V_i and Q_i (slope of the active line) on the points ds."""
        lines = np.array(self.single_envelope_lines(i))  # (m, 2) columns C, Q
        ds = np.asarray(ds, dtype=float)
        vals = lines[:, 0][None, :] + ds[:, None] * lines[:, 1][None, :]
        arg = vals.argmin(axis=1)
        V = vals[np.arange(len(ds)), arg]
        Q = lines[arg, 1]
        return V, Q

    # ----- serialisation (checkpoints) -----------------------------------
    def dump_state(self) -> dict:
        return dict(
            exact=[[list(k[0]), k[1], v] for k, v in sorted(self.exact.items())],
            single_lines={str(i): [list(map(float, l)) for l in ls]
                          for i, ls in self.single_lines.items()},
            counters=dict(n_milp=self.n_milp, n_milp_single=self.n_milp_single,
                          n_milp_coal=self.n_milp_coal, n_nonoptimal=self.n_nonoptimal,
                          max_gap=self.max_gap, milp_time=self.milp_time, n_lp=self.n_lp),
        )

    def load_state(self, state: dict) -> None:
        for S, d, sol in state["exact"]:
            self.exact[(tuple(S), float(d))] = sol
            self.solved_at[tuple(S)].add(float(d))
        self.single_lines = {int(i): [tuple(l) for l in ls]
                             for i, ls in state["single_lines"].items()}
        for k, v in state["counters"].items():
            setattr(self, k, type(getattr(self, k))(v))
