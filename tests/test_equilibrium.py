"""gap_bounds on hand-made step functions; find_blocks."""
import numpy as np

from ally.equilibrium import F, find_blocks, gap_bounds

C0, DMAX = 0.5, 5.0


def test_unique_equilibrium_has_zero_lower_bound():
    delta = np.array([0.5, 1, 1.5, 2, 2.5, 3, 4, 5.0])
    Q = np.full(len(delta), 4.0)          # F = 0.5 + 1/4 = 0.75 everywhere
    W = 100 + 4.0 * (delta - 0.5)         # W' = Q
    b = gap_bounds(delta, W, Q, phi=1.0, c0=C0, dmax=DMAX)
    assert b["gapLB"] == 0.0
    assert b["k"] == 1 and b["j"] == 0
    assert b["gapUB"] >= 0.0


def test_two_equilibria_known_values():
    # Q = 2 on [0.5, 2), Q = 0.5 on [2, 5]; phi = 1.
    # Fixed points: d = 0.5 + 1/2 = 1.0 and d = 0.5 + 1/0.5 = 2.5.
    delta = np.array([0.5, 1, 1.5, 2, 2.5, 3, 4, 5.0])
    Q = np.array([2, 2, 2, 0.5, 0.5, 0.5, 0.5, 0.5])
    W = np.empty(len(delta))
    W[0] = 100.0
    for k in range(1, len(delta)):
        W[k] = W[k - 1] + Q[k - 1] * (delta[k] - delta[k - 1])
    assert np.allclose(W[[1, 4]], [101.0, 103.25])
    b = gap_bounds(delta, W, Q, phi=1.0, c0=C0, dmax=DMAX)
    assert b["k"] == 1 and b["j"] == 4
    assert abs(b["gapLB"] - (103.25 - 101.0) / 101.0) < 1e-12
    # both equilibria are on the grid and every other cell is excluded
    assert abs(b["gapUB"] - b["gapLB"]) < 1e-12
    # the true gap between the equilibria (both on the grid) is the lower bound
    assert b["gapLB"] >= 0.01


def test_bounds_bracket_true_gap_on_random_step_functions():
    """Exact fixed points of random step functions Q, sampled on a coarse grid."""
    r = np.random.default_rng(0)
    n_multi = n_wide = 0
    for _ in range(3000):
        m = r.integers(1, 7)
        br = np.r_[C0, np.sort(r.uniform(C0, DMAX, m)), DMAX]   # breakpoints
        q = np.sort(r.uniform(0.1, 5.0, m + 1))[::-1]
        cost = lambda d: 50 + sum(q[i] * np.clip(d - br[i], 0, br[i + 1] - br[i])
                                  for i in range(m + 1))
        phi = r.uniform(0.1, 6.0)
        # at a jump F is set-valued; only one-sided values are fixed points
        fp = [x for i in range(m + 1)
              for x in [min(DMAX, C0 + phi / q[i])]
              if br[i] <= x < br[i + 1] or (i == m and x == DMAX)]
        grid = np.r_[C0, np.sort(r.uniform(C0, DMAX, 5)), DMAX]
        Qg = q[np.clip(np.searchsorted(br, grid, side="right") - 1, 0, m)]
        Wg = np.array([cost(d) for d in grid])
        b = gap_bounds(grid, Wg, Qg, phi, C0, DMAX)
        assert fp
        assert grid[b["lo"]] - 1e-9 <= min(fp) <= grid[b["k"]] + 1e-9
        assert grid[b["j"]] - 1e-9 <= max(fp) <= grid[b["hi"]] + 1e-9
        true = (cost(max(fp)) - cost(min(fp))) / cost(min(fp))
        assert b["gapLB"] <= true + 1e-9 <= b["gapUB"] + 2e-9
        n_multi += len(fp) > 1
        n_wide += b["gapLB"] > 0
    assert n_multi > 100 and n_wide > 20


def test_F_edge_cases():
    assert F(0.0, 1.0, C0, DMAX) == DMAX
    assert F(1e6, 1.0, C0, DMAX) >= C0
    assert F(1e-6, 1e3, C0, DMAX) == DMAX  # capped


def test_find_blocks():
    freq = np.full((6, 40), 0.3)
    freq[2:4, 10:14] = 0.8
    found, best = find_blocks(freq, thr=0.5, nk=2, nphi=4)
    assert found and best == (2, 3, 10, 13)
    freq2 = np.full((6, 40), 0.3)
    freq2[0, :] = 0.9          # a single kappa row cannot form a block with nk=2
    assert find_blocks(freq2, thr=0.5, nk=2, nphi=4)[0] is False
    freq3 = np.full((6, 40), 0.5)  # exactly one half is not "more than half"
    assert find_blocks(freq3, thr=0.5, nk=2, nphi=4)[0] is False
