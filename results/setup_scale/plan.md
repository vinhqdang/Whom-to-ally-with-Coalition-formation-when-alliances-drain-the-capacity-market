# Setup-cost scale: plan fixed before the runs

Seeds 300 to 303, three pairs each, settings base and tight, gamma = 0, script `experiments/setup_scale.py`, 20 s per solve.

Measure: d50, the smallest leaving cost on the grid at which a pair keeps half of S_IR, as an amount (d50 times the sum of stand-alone costs at that kappa), over the pairs that save at least 0.5% at every kappa compared.

The claim "a pair is hardest to hold at intermediate setup costs" is supported if the median amount at some kappa in {0.1, 0.25, 1, 4} is above the medians at both kappa 0.02 and kappa 16. Otherwise it is not supported by these instances.
A cell whose solves stop with a gap that leaves d50 open is reported apart.
