# Numerical checks of theory/pair_theory.tex

Script: `experiments/theory_checks.py`. Test seeds 0..4 only.

| Check | Result |
|---|---|
| Reduction from PARTITION (30 random lists) | 30 of 30 agree with the claim |
| Dead-zone instance (34 values of delta) | all agree |
| Value of leaving, point formula against exact function (25,200 points) | largest error 3e-11 |
| Lower bound without setups (45 cases) | no violation; 24 cases have delta_0 = 0 up to rounding |

Jumps in randomly generated pairs. S is evaluated on a grid of 10% steps of S_IR; a jump is a stretch of the grid reached at the same leaving cost.

| Case | pairs used | jump of at least 20% of S_IR (gamma 0 / 0.5 / 1) | solves stopped at the time limit |
|---|---|---|---|
| no setup | 5 | 0 / 0 / 0 | 0 of 150 |
| kappa 0.25 | 8 | 0 / 0 / 0 | 0 of 240 |
| kappa 1 | 11 | 0 / 0 / 0 | 35 of 330 |
| kappa 4 | 15 | 0 / 0 / 1 (30%, not proven: time limit) | 238 of 450 |

Reading: the dead zone of Theorem "dead" exists by construction but large jumps are rare in the generated data. Steps shorter than 10% of S_IR are not seen on this grid. The comparison with no setup rests on 5 pairs.

## Two forces on an alliance (`theory/two_forces.tex`)

`python experiments/two_forces_checks.py` (about one minute) writes `two_forces.json`: random fixed volumes for the single-peak theorem, menus of plans
from the lot-sizing oracle (test seeds 0 to 3, six plants) for the pair identity and bounds, and how often merging does not add traded volume.
Relative volumes at high spreads are sensitive because traded volume is small there.

## Alliances that feed the market (`theory/setups_feed.tex`)

`python experiments/setups_feed_checks.py` (about 20 seconds) writes `setups_feed.json`: the two examples, random small cases without setups, and,
for all 60 pairs of the four test instances, the spread intervals on which the gross gain of an alliance falls by more than the solver's bounds allow.
With setups this happens in 148 of 600 intervals (47 of 60 pairs), with fewer setups than the members alone in 147 of them, and in none if the members'
setups are kept. Without setups it happens in none. The chain example and a few random small cases show that feeding without setups is possible in principle.
