# Certified best and worst stable partitions from few block problems

Model, stability and notation as in `stable_range.md`. Code: `experiments/lazy_range.py`. Block costs: `experiments/block_truth.py` (each solve independent, relative gap 1e-4).

**Idea.** A block S at a tick d is one stochastic lot-sizing problem. Most of them do not affect the answer. Keep a range for the cost V_S(d) and the volume q_S(d), and solve only when a decision needs it.

**Ranges.** They follow from three facts: V_S is concave and nondecreasing in d; every plan solved at one tick is feasible at all others; and V_S(0) is the sum of the single-firm values, since pooling is worthless when trade is free.
- Lower bound on V_S(d): chord between the nearest solver lower bounds on either side, starting at (0, V_S(0)); and the largest lower bound at a smaller tick.
- Upper bound on V_S(d): the line (cost + slope times volume) of every solved plan; the sum of the upper bounds of any two parts of S. Both are enlarged by 1.01e-4, because the solver may return a plan that is worse than the best by the gap.
- Volume: the slope of V_S to the left bounds q_S(d) from above, and the slope to the right bounds it from below.

**Search.** Partitions are taken in order of their optimistic cost. If some merge or split surely pays, the partition is dropped. If none can pay and the cost is exact, it is the answer, because no partition left has a better optimistic cost.
Otherwise one block problem is solved: the widest range in the change that looks most profitable. The dearest stable partition is found in the same way from the other end.

**What the certificate means.** Stability is judged on the solver's returned values (gap 1e-4), and a change counts as profitable only if it saves more than 2e-4 of the cost involved. The certificate is exact for that game.

## Results

Share of the block problems with two or more firms that had to be solved (nine cells per instance: r = .05, .1, .15 and k = .1, .2, .4):

| firms | instances | partitions | cheapest | dearest | both | range over cells (both) |
|---|---|---|---|---|---|---|
| 6 | 4 | 196 | 19.0% | 24.0% | 20.8% | 10.7 to 35.6% |
| 10 | 2 | 99,146 | 20.5% | 25.8% | 22.6% | 12.5 to 38.0% |

One instance with 12 firms (3,305,017 partitions, k = .2 only, `summary_N12_s0.json`): cheapest / dearest / both need 20.7 / 25.3 / 20.7% at r = .05, 26.5 / 40.0 / 36.6% at r = .1 and 18.3 / 22.6 / 19.4% at r = .15.
The mean for "both" is 25.6%, against 23.6% in the same cells with 10 firms. These values were not compared with full enumeration: "mismatches 0" in that file only says that separate and joint runs agree. The dearest stable partition costs 3.2, 7.0 and 4.7% more than the cheapest.
One search takes 60 to 105 s, mostly for going through the partitions, and is not included in the shares.

Measured in solver time instead of number of problems, "both" is 22.9% on average with 10 firms (6.9 to 45.6%): the problems it needs are sometimes the slow ones.
"Both" can be below "dearest alone", since the first search helps the second. Not counted: the single firms (110 small problems at the ticks and 10 at zero spread with 10 firms).

**Two baselines, 10 firms.** Evaluate partitions exactly and solve a block the first time it is needed, with the same order of partitions: 41.7 to 81.8% ("both"). Updating that order with the ranges changes little (same figures for "both").
So the saving comes from deciding with ranges, not from the order. These are two simple baselines, not the best possible ones.

**Checks.**
- Cheapest and dearest equal full enumeration in all 54 cells (36 with 6 firms, 18 with 10), in separate and in joint runs.
- An independent review replaced every entry not counted as solved by garbage; path and answer did not change.
- That review also found an error in the first version: the volume range used the solver's value where it must use the solver's lower bound. It gave a wrong answer in 16 of about 930,000 searches on artificial games built to provoke it, and none on the lot-sizing data. After the correction, 450,720 searches on the same kind of games gave no wrong answer and no violated range.

## Limits
- Two instances with 10 firms and one with 12 only. The runs replay stored solves, so the reported time is the sum of stored solver times, without warm starts.
- The share does not fall from 6 to 12 firms, so the saving looks like a constant factor of about 4 to 5, not a better growth rate.
- All partitions are listed. This limits the number of firms.
