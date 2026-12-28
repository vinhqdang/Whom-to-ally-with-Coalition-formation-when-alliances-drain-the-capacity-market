# Which policy removes the bad stable partitions?

Exploration on seeds used before (6 firms: 12 instances, 108 cells; 10 firms: 2 instances, 18 cells). Levels were fixed before the
first run. Rule set in advance: a policy passes if it cuts the mean loss of the worst stable partition by at least half.
Script `experiments/policy_probe.py`, table `results/policy_probe/summary.txt`. "Stable" here includes redividing two alliances.

## Result

Excess = worst stable minus cheapest partition, both under the policy, % of the cheapest cost without policy (mean).

| Policy | 6 firms | cut | 10 firms | cut |
|---|---|---|---|---|
| none | 1.57 | | 2.69 | |
| fee on alliances, 5% of a mean firm's cost per extra member (largest level) | 1.24 | 21% | 2.05 | 24% |
| dues pay 25% of the market's fixed cost | 1.42 | 9% | 2.84 | -5% |
| dues pay 50% | 0.90 | 43% | 1.70 | 37% |
| dues pay 75% | 0.53 | 66% | 0.94 | 65% |
| dues pay 100% | 0.03 | 98% | 0.08 | 97% |
| movers pay all harm to others (reference) | 0.51 | 68% | 1.61 | 40% |

- **The fee fails.** An independent check tried 19 levels in 7 forms on the 6-firm data; the best uniform one cut 28%. A level chosen
  in hindsight for each cell would cut 73%, so the statement is about uniform fees only.
- **Dues pass from 75%.** They also make the cheapest partition itself cheaper (by 1.96% at 75%, 10 firms), a separate effect.
- **A small dose can backfire on the structure**: at 25% the excess is larger than without policy in 13 of 18 cells with 10 firms and
  44 of 107 with 6. The total cost of the worst stable partition still falls on average, because the price effect is larger.
- With merging and splitting only, full dues leave 0.57% (6 firms) and 0.68% (10 firms).

## Proposition (full dues)

Let V_S(d) = min over the plans of S of a + dq, with a plan set that does not depend on d, let the coordination cost not depend on d,
and let c0 be the real unit cost of volume. If dues pay the whole fixed cost phi, the spread is c0 for every partition. Then
(i) every change that pays for its movers lowers the industry's real cost; (ii) the cheapest partition is stable under any set of
moves; (iii) it costs no more than any partition at any spread.

*Proof.* At spread c0 the real cost is the sum of U_S(c0) plus phi, so a change of the movers' payments is the change of the real
cost: (i), and (ii) follows. For a partition P at spread d with chosen plans (a, q), its real cost is the sum of a + c0 q + coordination
cost, plus phi, which is at least the sum of U_S(c0) plus phi, hence at least that of the cheapest partition at c0. This gives (iii).

This is marginal-cost pricing with a two-part tariff. **It is not a new idea** and earlier notes already list the two-part remedy as not
claimable (`literature/novelty_check.md`, section 5: Lo Prete and Hobbs 2016). It needs dues that do not depend on alliances or volume,
and firms that cannot avoid the dues by leaving.

## Limits

- Dues are 6.9% of industry cost on average at 100% (2.9 to 12.8, 6 firms). With equal dues 221 of 642 firm-cells lose against the worst
  stable partition without policy (payments inside an alliance shared in proportion to stand-alone cost).
- **The market does not always cover its cost.** At the cap, the spread can bring in less than phi. This happens in 32 of 107 cells
  (6 firms) at the worst stable partition; the shortfall is 2.7% of real cost on average there and is counted in the real cost, but
  nobody in the model pays it. The official experiment must say who pays or report these cells apart. In the 75 cells where
  best and worst both cover phi, the order of the policies is the same.
- Two instances with 10 firms. One 6-firm cell has no stable partition and is left out.
- An independent implementation gave the same gaps in all 1,872 comparisons (6 firms, seeds 0-3).
  The 10-firm runs were not recomputed independently.
