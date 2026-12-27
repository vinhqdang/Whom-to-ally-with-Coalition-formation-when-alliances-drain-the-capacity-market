# Six firms, all 196 partitions: does feeding matter?

Exploration on seeds 0-11, already used for tests. Not a protocol result. Scripts: `experiments/feeding_matters_probe.py` (`solve SEED [high|none]`, then `analyse`). 12 cells per seed: phi ratio r in {.05, .1, .15, .2},
coordination cost k in {.1, .2, .4}. Alliances of at most 4. Solver gap at most 1e-4. Cost gaps are relative to the cheapest partition, in total real cost.

| | setups as in base (12 seeds) | setup cost x4 (4 seeds) | no setups (4 seeds) |
|---|---|---|---|
| mergers that lower the spread | 9.3% | 1.0% | 0% |
| useful mergers not made | 1.7% (mean loss 0.34%) | 1.7% (1.03%) | 0% |
| wasteful mergers made | 28% (mean waste 0.99%) | 18% (1.97%) | 11% (0.16%) |
| cheapest partition stable | 53 of 144 cells | 17 of 48 | 25 of 48 |
| best stable partition, mean cost gap | 0.46% | 1.00% | 0.07% |
| worst stable partition, mean cost gap | 3.48% | 3.83% | 0.22% |
| no alliances, mean cost gap | 4.25% | 0.23% | 0.04% |
| worst stable has fewer, larger blocks than the cheapest | 113 of 144 | 32 of 48 | 25 of 48 |

Stable: no two blocks gain by merging, no block gains by splitting in two, and no block's members together would rather leave one by one. Base restricted to seeds 0-3 gives 3.18% for the worst stable partition.

## Reading

- Feeding is real but rare, and it seldom stops a useful alliance. It cannot carry the paper.
- The loss comes from too many alliances. It is much larger with setups than without. Part of this is simply that alliances have little at stake without setups.
- The best stable partition is close to the cheapest one; the loss depends on which stable partition is reached.

## Limits

Merger percentages count every possible merger once, not mergers on a path from the start. Menus are solved at 11 spreads; between them the best of these plans is used. At r = .2 the spread is at its cap in most cells. The coordination cost is scaled to each variant's own market cost.
Protocol v2 tested harm to the whole industry against a different benchmark and ended NO-GO; these numbers do not reverse it.
