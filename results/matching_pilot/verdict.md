# Pilot: pairing 20 plants without solving every pair

**Outcome: the direction is stopped at the pilot stage.** The proposed pass mark was
"at least 2x faster (median over many data sets) than the lazy matching method adapted from
the literature". On three pilot data sets we get 1.28x to 1.52x, and the estimated
ceiling for any stopping rule is below 2x on all three.

## Setting
20 plants, 190 pairs, 14-node tree, gamma = 0.5, delta = 0.001. Every pair value is the optimal
durable joint plan (nobody wants to leave for working alone at any node). Target: a matching
proved optimal within 1%. Each pair was solved once, recording lower and upper bounds over CPU
time, and all methods were replayed on the same recordings.

- **Baseline:** 1 s on every pair, then lazy: only pairs in the current upper-bound matching are
  finished. It may resume a paused solve, and 1 s was the best of 1, 2, 4, 6 s on every data set.
- **Ours:** half-second slices on the pair that matters most, stopping as soon as the matching is certified.
- **Price bound:** S_pq <= psi_p(lambda) + psi_q(lambda), 2 s per pair to optimise lambda.
- **Ceiling:** cheapest set of stopping times that certifies the matching when every recording is
  known in advance.

## Results (CPU seconds)

| data set | all pairs | baseline | ours | speed-up | ours + price bound | ceiling (speed-up over baseline) |
|---|---|---|---|---|---|---|
| kappa 4, seed 0 | 5388 | 2645 | 2038 | 1.30x | 2489 | at most 1.92x |
| kappa 4, seed 1 | 8282 | 3828 | 2998 | 1.28x | 3414 | at most 1.85x |
| kappa 2, seed 0 | 6179 | 3918 | 2581 | 1.52x | 3198 | at most 1.66x |

The ceiling column divides the baseline by the proved lower bound of the ceiling problem with the
price bounds counted as free. Every method touches all 190 pairs.

## What this does and does not show
- The price bound does not help: the matching under it is 1.31 to 1.85 times the optimum, and it does
  not pay for its own time. Given for free it changes our time by between -2% and +3%.
- Three data sets only. The pass mark was agreed but never frozen in a protocol file, and no decision
  data were run, because the mark looks out of reach.
- The ceiling is an estimate: it uses a grid of stopping times and ignores odd sets larger than three.
  It holds for this pair model and solver; a much stronger pair formulation is not ruled out.
- In kappa 4, seed 1, 2 of 190 pair solves hit the 400 s limit (largest remaining gap 377); their
  recorded bounds are used as they stand, and the final matching is still certified within 1%.
- Resuming solves was tested separately, but the comparison itself is a replay of recordings.

Scripts: `experiments/matching_pilot/` (run from this folder); output: `comparison.txt`.
