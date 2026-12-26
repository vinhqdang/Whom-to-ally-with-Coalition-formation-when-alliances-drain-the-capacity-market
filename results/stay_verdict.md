# Protocol v3: verdict

Seeds 200..229, 90 pairs, all 150 run files complete. Numbers: `stay_report.md` (frozen rule), `stay_explore.txt` (exploratory).

**Formal verdict: INCONCLUSIVE.** 32 pairs count, 29 have usable solves for C1, 30 are required.

| criterion | result |
|---|---|
| C1, larger setup makes alliances less durable | fails: 0 of 29 pairs |
| C1 with the levels exchanged | 24 of 29 (83%), none the other way |
| C2, stock is the reason at kappa 4 | fails: at most 9 of 32 (28%), 50% needed |
| C3, a constraint on average breaks | holds: 21 to 30 of 32 pairs, depending on gamma |
| C4, fairness costs | holds: 13 to 22 of 32 pairs, depending on gamma |

At a leaving cost of 1% the exchanged C1 fails too (18 of 32, 56%, and 2 the other way). At 0 it holds as in the main case.

## After seeing the results (not part of the rule)

- GO is ruled out whatever the time-limited solves would give: C1 has no pair in its favour and bounds allow none. For the three
  unusable pairs the solver bounds already show a lower threshold at kappa 4, which gives 27 of 32 (84%). The formal verdict is not changed.
- The size of the gain S_IR / sum V separates the cells better than kappa. At gamma 0.5 the median kept share is below 10% in every group with
  a gain under 2%, at every kappa, and 46% or more in every group with a gain above 4%. A high setup cost seems to hold the pair together because it makes the
  gain large. This is a pattern in the data, not a proof.
- Median lot size hardly changes from kappa 0.25 to 2 (113 to 121 units at gamma 0.5) and rises to 187 at kappa 4.

## Limits

58 of 90 pairs are left out because full commitment saves less than 0.5% at some kappa. One generator, six periods, pairs only.
