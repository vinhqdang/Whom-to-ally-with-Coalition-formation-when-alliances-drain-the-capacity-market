# Go / no-go protocol

Fixed before any equilibrium computation was run. Only solver timing had been
measured beforehand (instance seed 999, not used below); that pilot printed V
and Q for a few single coalitions, but no F, no partition and no fixed point.
Parameters below must not be changed in response to results.

## 1. Model as implemented

Plants i=1..N, periods t=1..T, equiprobable scenarios w. All demand is revealed
before second-stage decisions. For a coalition S and half-spread delta:

    V_S(d) = min sum f_i y_it + E[ v x + h I + b B ] + E sum_t [ lam Z_t + d |Z_t| ]
    Z_t = sum_{i in S} ( x_it + tau_i y_it - K_i )

Since d < lam, wasting hours is never optimal, so z = x + tau y - K holds with
equality. M is non-binding (total scenario demand), so production is written in
facility-location form: q[i,s,t,w] = fraction of demand D[i,t,w] produced in
period s, q <= y[i,s]. The unit cost is v + h(t-s) if s<=t, v + b(s-t) if s>t.
Leaving demand unmet at T costs b(T-1-t) + b_T (0-based t); with b_T = 50 this
is dominated as soon as the plant has one setup, and zero setups are dominated.
This is equivalent to the inventory form; tests check it.

## 2. Base configuration

| item | value |
|---|---|
| N, T, scenarios | 10, 6, 20 |
| seeds | 0..19 |
| max coalition size | 4 |
| mean demand mu_i | U(50,150) |
| period profile s_it | U(0.7,1.3) |
| demand D | max(0, mu_i s_it (1 + 0.3 eps)), eps iid N(0,1) |
| setup hours tau_i | 0.1 mu_i |
| capacity K_i (per period) | (mu_i + tau_i)/U(0.8,1.1) |
| setup cost f_i | TBO^2 h mu_i / 2, TBO ~ U(1,3), using h = 1 |
| v, h, b, b_T, lam | 5, 1, 4, 50, 10 |
| c0, delta_max | 0.5, 5 |
| delta grid | 0.5 .75 1 1.25 1.5 2 2.5 3 3.5 4 5 |
| kappa | k * mean_i u_i(delta_max), k in {.01,.025,.05,.1,.2,.4} |
| phi | r (delta_max-c0) Q_solo(c0), r: 40 log-spaced values in [.005,1] |
| MIP relative gap / time limit | 1e-4 / 120 s |

All data are synthetic.

## 3. Equilibrium computation

W(d) is concave with slope Q(d) in its superdifferential, F(d) = min(delta_max,
c0 + phi/Q(d)) is nondecreasing. On the grid, without any interpolation:

- F(d_k) <= d_k implies a fixed point in [c0, d_k];
- F(d_j) >= d_j implies a fixed point in [d_j, delta_max].

Let k be the first grid index with F(d_k) <= d_k and j the last with
F(d_j) >= d_j. No fixed point lies in [d_l, d_{l+1}) if F(d_l) >= d_{l+1}, nor
in (d_{l-1}, d_l] if F(d_l) <= d_{l-1}. Let lo be the first index with
F(d_lo) < d_{lo+1} and hi the last with F(d_hi) > d_{hi-1}. The relative cost gap between the two extreme equilibria then
satisfies

    gapLB = max(0, W(d_j) - W(d_k)) / W(d_k)          (0 if j <= k)
    gapUB = (W(d_hi) - W(d_lo)) / W(d_lo)

An interior fixed point satisfies (d - c0) Q(d) = phi, so more than one exists
only where R(d) = (d - c0) Q(d) is not increasing.

The extreme fixed points are the limits of monotone iteration from c0 and
delta_max. Finite instances make Q a step function, so tiny jumps always create
trivially close pairs; the 1% threshold removes them.

The control forbids coalitions (kappa = infinity) and uses the same phi. It only
needs single-plant problems, so it uses 200 equally spaced points on [c0, delta_max].

## 4. Decision rule

A (kappa, phi) cell is, for one seed:

- **multiple** if gapLB >= 1% (covers criteria 1 and 3);
- **attributable** if multiple and control gapUB < 1% (criterion 2);
- **indeterminate** if gapLB < 1% <= gapUB. Counted as not multiple.

**GO** iff there is a block of at least 2 adjacent kappa values by at least 4
adjacent phi values (factor about 1.5 in phi) in which every cell is
attributable for more than half of the seeds. Otherwise **NO-GO**.

Also reported, without changing the verdict: the block test for "multiple"
only; the weaker reading of criterion 2 (control gapUB at most half of the
treatment gapLB); the verdict if indeterminate cells were counted as multiple;
core emptiness (LP-IP gap of set partitioning) and epsilon; coalition sizes;
share of coalitions at the size cap; volumes.

## 5. Secondary configurations

Seeds 0..7, one change each, reported in full, cannot turn NO-GO into GO:
`h3` (h = 3, f unchanged), `cv5` (demand CV 0.5), `tbo` (TBO ~ U(0.5,1.5)),
`dmax8` (delta_max = 8, grid extended by 6.5 and 8).
If many coalitions sit at the size cap, part of the base case is rerun with a larger cap.

## 6. Amendments

1. Before any seed was run: the first version bounded the extreme fixed points by
   the neighbouring grid points [d_{k-1}, d_k] and [d_j, d_{j+1}]. That is wrong,
   since F may cross the diagonal twice between grid points. gapUB now uses the
   valid exclusion rule in section 3. gapLB, thresholds and parameters are unchanged.
2. After the base run (verdict NO-GO under section 4), before any finer run: the
   11-point delta grid leaves most seeds indeterminate for small phi, while the
   control has 200 points. Config `fine` repeats the base case with the same seeds,
   kappas and phi on about 60 delta values (the 11 base points plus steps of 0.06
   on [0.5, 2] and 0.12 on [2, 5]). It applies the rule of section 4 unchanged. The
   base verdict stays on record. If `fine` disagrees, both are reported as such.
3. More than half of the plants sit in size-4 coalitions at the two smallest kappas,
   so the larger-cap check of section 5 is triggered: base, seeds 0..3, cap 5.
4. Before any secondary or cap-5 result existed: these runs also use the fine delta
   grid (`dmax8` extends it to 8 in steps of 0.25), so that their cells are not
   dominated by indeterminate outcomes.
