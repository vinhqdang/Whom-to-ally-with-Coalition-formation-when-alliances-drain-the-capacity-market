"""Fixed-point and gap bounds on the delta grid (protocol section 3)."""
from __future__ import annotations

import numpy as np

TOL = 1e-9


def F(Q, phi: float, c0: float, dmax: float) -> np.ndarray:
    """Intermediary spread F = min(dmax, c0 + phi/Q); F = dmax when Q = 0."""
    Q = np.asarray(Q, dtype=float)
    safe = np.maximum(Q, 1e-300)
    return np.where(Q <= 1e-9, dmax, np.minimum(dmax, c0 + phi / safe))


def gap_bounds(delta, W, Q, phi: float, c0: float, dmax: float) -> dict:
    """Bounds on the relative cost gap between the extreme equilibria.

    delta: increasing grid (last point = dmax), W: total cost on the grid,
    Q: volume on the grid. Returns grid indices k, j
    (certified fixed points in [c0, d_k] and [d_j, dmax]), lo, hi (all fixed
    points lie in [d_lo, d_hi]) and gapLB, gapUB.
    """
    delta = np.asarray(delta, dtype=float)
    W = np.asarray(W, dtype=float)
    n = len(delta)
    Fv = F(Q, phi, c0, dmax)
    below = np.nonzero(Fv <= delta + TOL)[0]
    k = int(below[0]) if len(below) else n - 1
    above = np.nonzero(Fv >= delta - TOL)[0]
    j = int(above[-1]) if len(above) else 0
    gapLB = 0.0
    if j > k:
        gapLB = max(0.0, W[j] - W[k]) / W[k]
    # No fixed point lies in [d_l, d_{l+1}) if F(d_l) >= d_{l+1}, nor in
    # (d_{l-1}, d_l] if F(d_l) <= d_{l-1}, because F is nondecreasing.
    can_lo = np.nonzero(Fv[:-1] < delta[1:] - TOL)[0]
    lo = int(can_lo[0]) if len(can_lo) else n - 1
    can_hi = np.nonzero(Fv[1:] > delta[:-1] + TOL)[0]
    hi = int(can_hi[-1]) + 1 if len(can_hi) else 0
    gapUB = max(0.0, W[hi] - W[lo]) / W[lo]
    return dict(k=k, j=j, lo=lo, hi=hi, gapLB=float(gapLB), gapUB=float(gapUB))


def find_blocks(freq, thr: float = 0.5, nk: int = 2, nphi: int = 4):
    """Largest rectangle of adjacent (kappa, phi) cells all with freq > thr.

    freq: array (n_kappa, n_phi). Returns (found, best) where best is
    (k0, k1, p0, p1) inclusive bounds of the largest block, or None.
    """
    freq = np.asarray(freq, dtype=float)
    nK, nP = freq.shape
    best = None
    best_area = 0
    for k0 in range(nK):
        for k1 in range(k0 + nk - 1, nK):
            for p0 in range(nP):
                for p1 in range(p0 + nphi - 1, nP):
                    sub = freq[k0:k1 + 1, p0:p1 + 1]
                    if sub.min() > thr:
                        area = (k1 - k0 + 1) * (p1 - p0 + 1)
                        if area > best_area:
                            best_area = area
                            best = (k0, k1, p0, p1)
    return best is not None, best
