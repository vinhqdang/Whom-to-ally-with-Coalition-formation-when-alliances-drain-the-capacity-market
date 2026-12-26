"""Exact no-alliance benchmark: V_i(delta) and its slopes for single plants.

V_i is concave and piecewise linear. It is traced by solving at the intersection of
neighbouring supporting lines until the intersection lies on V_i. Plants are solved with
a gap of 1e-9, so nothing depends on the tolerance used for coalitions.
"""
from __future__ import annotations

import numpy as np

from .bnb import solve_bnb


def exact_lines(inst, i: int, a: float, b: float, tol: float = 1e-7) -> np.ndarray:
    """All supporting lines (C, Q) of V_i on [a, b], in order of decreasing Q."""
    def at(d):
        s = solve_bnb(inst, (i,), d, gap=1e-9)
        return s["C"], s["Q"]

    lines = []

    def rec(l, r):
        if abs(l[1] - r[1]) < 1e-7:
            return
        x = (r[0] - l[0]) / (l[1] - r[1])
        m = at(x)
        if m[0] + x * m[1] >= l[0] + x * l[1] - tol:
            return
        rec(l, m)
        lines.append(m)
        rec(m, r)

    l, r = at(a), at(b)
    lines.append(l)
    rec(l, r)
    lines.append(r)
    return np.array(lines)


def exact_control(inst, deltas) -> tuple:
    """Total cost W_0 and the smallest and largest minimising volume at each delta."""
    d = np.asarray(deltas, float)
    W, Qlo, Qhi = np.zeros((3, len(d)))
    for i in range(inst.N):
        L = exact_lines(inst, i, inst.cfg.c0, inst.cfg.dmax)
        v = L[:, 0] + d[:, None] * L[:, 1]
        m = v.min(1)
        W += m
        on = v <= m[:, None] + 1e-6
        Qlo += np.where(on, L[:, 1], np.inf).min(1)
        Qhi += np.where(on, L[:, 1], -np.inf).max(1)
    return W, Qlo, Qhi
