"""Cell statistics of protocol v2 (section 2) for one seed, kappa and phi."""
from __future__ import annotations

import numpy as np

from .equilibrium import gap_bounds


def harm_cell(grid, W, Q, core_gap, cd, cW, cQ, phi, c0, dmax, tol=1e-3) -> dict:
    a = gap_bounds(grid, W, Q, phi, c0, dmax)      # alliances allowed
    b = gap_bounds(cd, cW, cQ, phi, c0, dmax)      # alliances banned
    lo, hi, elo, ehi = a["lo"], a["hi"], b["lo"], b["hi"]
    WAe = float(np.interp(cd[ehi], grid, W))
    T = W[0] + phi                                 # grid[0] = c0
    return dict(
        h=W[lo] / cW[ehi] - 1.0,
        benefit=1.0 - W[hi] / cW[elo],
        stable=bool((core_gap[lo:hi + 1] <= tol * W[lo:hi + 1]).all()),
        open=bool(grid[hi] < dmax - 1e-9),
        direct=(cW[ehi] - WAe) / cW[ehi],
        spread_loss=(W[lo] - WAe) / cW[ehi],
        excess_allow=W[lo] / T - 1.0,
        excess_ban=cW[elo] / T - 1.0,
        d=grid[lo], e=cd[ehi])
