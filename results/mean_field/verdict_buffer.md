# Does stock hold partnerships together in a large market, and is there enough of it?

Model: `experiments/mean_field/buffer.py`. Very many identical plants choose a stock level once; expected demand moves among 5 levels; a pair pools stock and splits the saving equally;
plants meet at random and may leave a partner without paying; a new link costs f. 60 random instances (seeds 0-59), 54 used (2 gave no solution, 4 had almost no gain from pairing).

Checks: a single plant with the same stock as everybody gets exactly the population value (12 cases, 8 digits); a 1,500-plant simulation agrees on payoff, share of single plants and rate of being left (2 cases, payoff within 0.13%).

## Result
- **Stock is glue: yes.** Higher stock lowers the rate of being left in all 54 instances.
- **The market holds too little of it: no.** The conjecture is refuted. Equilibrium stock is above the best level in 72% of instances and below it in 13%.
- **Why.** With leaving forbidden, over-stocking is even more common (100%). So it comes from the split of the saving: stock improves a plant's position when acting alone, and with it its share.
  Leaving pushes the other way (stock error smaller than with leaving forbidden in about three quarters of instances), as the conjecture says, but is the weaker force.
- **Size.** Cost above the best stock: median 0.4%, 90th percentile 2.6%, maximum 8.8%. As a share of what pairing saves: median 2%, 90th percentile 14%. Largest when holding stock is cheap (h = 0.05: median 10% of the saving, 12 instances).
- A minimum gain required before a partner may be left saves more than correcting stock in 59% of instances (median 0.7% of cost); both together 1.6%.

Forbidding leaving altogether raises stock in 80% of instances and is about neutral for cost (median change 0.02%, from -2.2% to +1.9% between the 10th and 90th percentiles).

## Limits
Identical plants; equal split measured against working alone at that moment; no payment to the partner left; small random taste in decisions; one steady state per stock level is computed;
"best" means the best common stock level given how plants choose partners. Nothing here is proved.

## Reading
The two forces are known separately (`literature/novelty_check_v14.md`): over-investment to improve bargaining, and too much switching. What was not found is their partial cancellation, and it is small in typical cases.
