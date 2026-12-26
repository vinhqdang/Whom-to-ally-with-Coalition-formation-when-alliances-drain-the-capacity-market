# Eriksen and Kazempour (2026). Sharing the Gains of Aggregation: Cooperative Imbalance Cost Allocation. arXiv:2609.39398v1

## 1. Problem, model, solution concept
- A facilitator pools consumers' residual imbalances and allocates the imbalance cost.
- Imbalance netting game (Def. 1): c(S) = Σ_t λ_{t,S} Δ_{t,S} (eq. 4), Δ additive across members (§II-A). Two-price settlement (eq. 3): helping the system settles at day-ahead (zero spread), harming pays a spread.
- Stochasticity enters only through newsvendor bids (eq. 1); c(S) is computed ex post. No production decisions.
- Solution concept: core (Def. 9) of the grand coalition; six allocation rules plus a flat-rate benchmark (§III).
- Price taking (Remark 3): "the spread a coalition faces changes only when its net position switches between helping and harming the power system, not when its imbalance volume grows."

## 2. Main results
- §II-C: subadditive ("the pooled imbalance cost never exceeds the sum of the consumers' standalone imbalance costs"), not concave (counterexample).
- Thm. IV.4 (Lemmas IV.1–IV.3): marginal cost contribution is budget balanced iff no single removal changes the spread (eq. 16); otherwise deficit.
- Prop. IV.5: marginal cost contribution and VCG are group rational. Eq. 13a: VCG = MCC − marginal price.
- Thm. IV.7: Gately point well defined iff c(N) < Σ c({i}), stated as equivalent to some hour with λ_{t,N} ≠ 0 and Σ_i Δ_{t,i} < Σ_i |Δ_{t,i}| (eq. 18b). Cor. IV.8: aligned imbalances give an inessential game.

Caution on eq. 18b and Cor. IV.8 (our check, not in the paper):
- Σ Δ < Σ |Δ| also holds when all imbalances are negative, where nothing is netted; |Σ Δ| < Σ |Δ| is what mixing signs means.
- λ_{t,N} ≠ 0 is not necessary for a gain: system short, Δ = (−1, +2) gives standalone cost positive, grand-coalition cost zero and zero grand spread.
- Do not cite the equivalence as stated.

## 3. Algorithm, instances, sizes, run times
- No optimization algorithm for coalition formation. Costs of coalitions are evaluated directly; nucleolus by sequential LPs (§III-D).
- Case study: 19 consumers, Danish DK1 data 2024, 8,784 hours (§V-A). No run times reported; only evaluation counts (Table I).
- Findings: 10% cost saving for the grand coalition (§V-B); budget-balanced game-theoretic rules are in the core on this data, flat rate is not (Table II).

## 4. Prices, externalities, welfare
- Market spreads are exogenous. The spread applied to S depends on the sign of S's own net position, not on market volume or on how others are partitioned.
- No externalities between coalitions; no coalition structure problem (grand coalition only; other coalitions appear in Fig. 4 and in deviation tests).
- No welfare loss from aggregation. "price-making portfolios" are listed as future work (§VI).

## 5. Overlap with the present work
Overlap:
- The source of the gain is netting of opposite positions before external settlement at a spread.
- Gain is non-negative and arises only from opposite positions within an hour (App. E; Thm. IV.7). Zero spread in all cases gives c(S) = 0 for all S, hence trivially no gain.

On our netting-gain bounds:
- The paper does not state G(S) ≤ spread × netted volume, nor any lower or upper quantitative bound, nor a proposition "no price difference, no gain".
- Its hourly structure does imply gain = spread × reduction in harmful-side volume in a given system state; this is a one-line consequence we should acknowledge as close, not claim as deep.
- It has no standalone-plan versus joint-plan distinction, because plans (bids) are fixed additively. Footnote 3 notes that joint bidding would only lower c(S), so reported gains are "a lower bound on the total value achievable through aggregation". This is the qualitative analogue of our lower bound at standalone plans.

Not contained (checked §I–VI, App. A–G):
- Lot sizing, integer decisions, capacity (machine hours), joint re-planning.
- Both a buy and a sell price λ ± δ applied to every trade (their helping side settles at day-ahead).
- Endogenous spread, equilibrium, externalities, total-cost increase.
- Partition optimization, column generation, column reuse, pruning bounds.

## 6. Closest works it cites
- Baeyens et al. (2013), coalitional aggregation of wind power.
- Guo, Pan, Gong (2021), aggregation of colocated data centers (marginal price allocation).
- Valencia Zuluaga and Oren (2025), uniform price allocation of aggregation gains.
- Mitridati et al. (2021), community markets; Vespermann et al. (2021), shared storage.
