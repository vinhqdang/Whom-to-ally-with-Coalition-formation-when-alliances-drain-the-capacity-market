# Cheapest and dearest stable partition: design note

**Model.** The spread takes values on a finite set of ticks d_0 < ... < d_m (d_0 = c0, d_m = cap). Block S has cost U_S(d) = V_S(d) + kappa_S and trades volume q_S(d) >= 0. For a partition P, Q_P(d) is the sum of q_S(d).
The market needs volume h(d) = phi/(d - c0) to break even at tick d, with h(d_0) = infinity, and the cap is always available. The spread delta(P) is the first tick with Q_P(d) >= h(d). P is *stable* if no two blocks gain by merging and no
block gains by splitting in two, where members can share money and everyone takes the new spread into account.

**Proposition (stability is a set of volume caps).** Fix P with spread d_l, and a change that replaces blocks O of P by blocks O'. Let t be the first tick with sum_{O'} U(d_t) >= sum_O U(d_l) (t = m+1 if there is none), and
D(d) = sum_{O'} q(d) - sum_O q(d). The change does not pay if and only if t <= m and Q_P(d) + D(d) < h(d) for every tick d < d_t.

*Proof.* V_S is a minimum of functions a + d*q with q >= 0, so U_S is nondecreasing in d. Hence the new blocks do better exactly when the new spread is below d_t. The new spread is the first tick with Q_P + D >= h, so it is below d_t
exactly when Q_P(d) + D(d) >= h(d) for some d < d_t. If t = m+1 the change pays at every spread. QED

For a fixed tick l, both t and D depend only on the blocks that change. All else enters through Q_P, which is linear in the choice of blocks. So for each tick the cheapest and the dearest stable partition solve a set partitioning
problem with conditional linear volume caps, and every cap points the same way: more volume elsewhere can only make a change more attractive.

**What was checked.** The proposition agrees with a direct check on 28,224 partitions (6 firms, 2,442 stable) in a scratch run. The integer programme (`experiments/stable_range_prototype.py`) gives the same optima as enumeration in 64 of 64 cases with 6 firms.

**Speed, one instance with 10 firms (r = .05, k = .2).**

| | cheapest stable | dearest stable |
|---|---|---|
| integer programme, big-M form | 50 s | 284 s |
| list all 99,146 partitions, sort, scan (`stable_range_enum.py`) | about 1 s for both | |
| computing the cost menus of all 385 blocks | 2.5 min on 4 cores | |

Values agree (34747.9 and 35742.4). The run was stopped after this cell for the integer programme.

**Consequence.** The integer programme as written is not useful at this size. The bottleneck is the block costs, each a stochastic lot-sizing problem at each tick. An algorithm worth publishing should
1. keep lower and upper bounds on U_S and q_S and solve a block only when the answer depends on it;
2. scan partitions in cost order using bounds, and use the volume caps to discard groups of partitions;
3. return certified best and worst stable partitions, with the share of block problems solved as the main measure.
Integer programming is of interest only if enumeration becomes too large (roughly 15 firms or more, not tested).
