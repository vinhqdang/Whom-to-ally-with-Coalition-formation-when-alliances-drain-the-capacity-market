# Protocol v2: when do alliances raise total cost?

Frozen before any seed listed in section 3 was generated or solved.

## 1. Why a new protocol

Protocol v1 asked whether alliances create a second, collapsed equilibrium. The answer was NO-GO
(`results/go_no_go.md`). An exploratory comparison on those runs suggested another effect: allowing alliances
can raise the total cost of all plants. That was seen after the fact, on the same seeds, at the largest k
tested. Results seen while designing this protocol: base, fine, fine cap 5 (seeds 0..3) and h3 (seeds 0..7).
The v1 runs cv5, tbo and dmax8 had not been analysed. None of seeds 0..19 is used below.

**Question.** Are there conditions under which each alliance pays for its members at the going spread, yet all
plants together pay more than if alliances were banned?

Theory: `theory/alliance_harm.tex`. In short, an hour withdrawn from the market saves its owner delta but saves
real resources of only c0, because the intermediary's fixed cost moves to the remaining traders.

## 2. Definitions

Model, instance generator and solver are those of protocol v1 (sections 1 to 3, with the fine delta grid).
`k` = kappa / mean_i u_i(delta_max), `r` = phi / ((delta_max - c0) Q_solo(c0)).

For one seed and one cell (k, r), let [d_lo, d_hi] be the grid interval proven to contain every equilibrium with
alliances and [e_lo, e_hi] the same without alliances (v1, section 3). W_A and W_0 are the total costs.

- **Certified harm**: h = W_A(d_lo) / W_0(e_hi) - 1. Since both costs are nondecreasing in the spread, h is a lower
  bound on the relative cost increase from *any* equilibrium without alliances to *any* equilibrium with
  them. The result cannot depend on equilibrium selection.
- **Stable enough**: the LP-IP gap of the partition problem is at most 0.1% of W_A at every grid point in
  [d_lo, d_hi]. An alliance equilibrium is then supported up to a subsidy ten times smaller than the
  harm threshold.
- **Harmful cell** for a seed: h >= 1% and stable enough.

## 3. Runs

| name | change from base | seeds |
|---|---|---|
| `harm_base` | none (N = 10) | 100..139 |
| `harm_h3` | h = 3 | 100..119 |
| `harm_cv5` | demand CV 0.5 | 100..119 |
| `harm_tbo` | TBO ~ U(0.5, 1.5) | 100..119 |
| `harm_dmax8` | delta_max = 8 | 100..119 |
| `harm_n14` | N = 14 | 100..119 |

k in {0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.4}. This extends the earlier grid upwards, because the effect sat at its edge.
r: 40 log-spaced values in [0.005, 1]. At most 4 plants per alliance. If more than 10% of plants are in size-4
alliances in the qualifying block, five `harm_base` seeds are rerun with cap 5.

## 4. Decision rule

A block is at least 2 adjacent k by at least 4 adjacent r values. "Most seeds" means more than half.

- **C1, existence and stability.** `harm_base` has a block in which every cell is harmful in most seeds.
- **C2, not one setting only.** At least 3 of the 5 other runs have a block in which every cell has certified harm
  h > 0 and is stable enough in most seeds.

**GO** if C1 and C2 hold. **NARROW** if only C1 holds: the effect is real but depends on the setting, and Vinh decides.
**NO-GO** if C1 fails. No threshold, grid or parameter is changed after seeing results. All runs are reported.
A verdict needs all seeds and all k values.

## 5. Reported in any case, without effect on the verdict

- C1 without the stability condition, and with h > 0 instead of 1%.
- How often alliances certifiably *lower* cost: W_A(d_hi) < W_0(e_lo).
- Where in harmful cells the market still trades: share of seeds whose alliance equilibria all lie below delta_max.
- Decomposition with e = e_hi, d = d_lo: direct saving W_0(e) - W_A(e) against the loss from the wider spread
  W_A(d) - W_A(e). W_A(e) is interpolated between grid points, so this split is approximate.
- Benchmark T* = W_A(c0) + phi, and the excess of both regimes over it (lower bounds).
- Violations of monotone W and Q, share of plants by alliance size, core emptiness.
- An independent HiGHS check of 5 random coalition values per seed.

## 6. Limits known in advance

Synthetic data from one generator; lambda is exogenous; one spread for all periods; one kappa for all pairs; alliances
take the spread as given; at delta_max the intermediary may not cover its fixed cost, and that loss is not
counted. **Novelty is not established** (see `literature/novelty_check.md`): uneconomic bypass and average-cost pricing of a fixed cost in
economics, and internalisation of trades in finance, may contain the same mechanism. This is checked by reading before any novelty claim.

## 7. Amendments made before any seed of section 3 was generated or solved

An independent check of the scripts on v1 data found the following. No threshold, grid, seed or parameter changes.

1. **Exact benchmark without alliances.** The stored no-alliance curve used a tolerance of 2e-4, which can miss a plan
   with a different volume. Then e_hi could be too low and h too high (up to 0.5 points on v1 data). W_0 and Q_0 are now
   computed exactly in the analysis (`src/ally/control.py`), with the smallest volume used for e_hi and the largest
   for e_lo where plans tie.
2. **Solver tolerance.** h uses W_A(d_lo) (1 - 1e-4), a lower bound given the solver gap. This also stops rounding noise from
   counting as h > 0. "Alliances lower cost" needs more than 1e-4.
3. **Cap-5 trigger.** The share of plants in size-4 alliances is averaged over the block's cells and seeds and, in each, over
   the grid points in [d_lo, d_hi].
4. **No early look.** The script evaluates nothing until all runs are complete, and stops if any solve missed its tolerance.
5. **Remaining approximation, reported.** Alliance volumes come from plans optimal to 1e-4. Without effect on the verdict,
   C1 is also reported with all alliance volumes raised by 3%, which lowers d_lo.
