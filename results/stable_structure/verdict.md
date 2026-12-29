# Best stable partition by column generation: first test

Theory: `theory/stable_structure.tex`. Code: `experiments/stable_structure/cg.py`. Checks: `brute.txt`. Runs: `runs.jsonl`.

**Fact.** An optimal solution of the set-partitioning LP never uses a coalition with an empty core. So stability constraints can be left out of the relaxation and of pricing.
If a partition reaches the LP value, the dual prices prove it is best, stable inside each group, and proof against merging and mixing groups.

**Correctness.** 25 games with 7 or 9 players against exhaustive search: 0 mismatches (best stable value, LP value with and without empty-core coalitions). Stability costs something in 2 of them. A run with 9 players and full pooling did not finish in 55 s and is not counted.

**Cooperative knapsack games**, drawn by the rule in arXiv:2609.11116 with our own seeds (not their instances); one core, HiGHS. Theirs: 16 threads, Gurobi 13.
| players | pooling | ours | theirs (their single instance, Table 3) |
|---|---|---|---|
| 16 | 0.5 | proved, 10 s | proved, 74 s |
| 18 | 0.5 | proved, 25 s and 20 s | 1800 s, gap 0.40% |
| 20 | 0.5 | proved, 119 s and 102 s | 1800 s, gap 0.12% |
| 24 | 0.5 | proved in 79 s; other seed 242 s, gap 0.056% | 3600 s, gap 0.64% |
| 30 | 0.5 | not finished in 240 s, **no valid bound** (2 seeds) | 3600 s, gap 0.94% |
| 16 | 1.0 | proved, 12 s | proved, 1800 s |

**Protection against merging.** In 4 of the 7 proved runs with 16 to 24 players the partition reaches the LP value, so no group of players can gain by any deviation, merging included. In the other 3 a subsidy of at most 0.031% of total value would be enough.

**Limits.** Different instances, solver and machine: this is an indication, not a head-to-head comparison. One or two seeds per size. Pricing (about 10 s per exact call) is the bottleneck at 30 players.
