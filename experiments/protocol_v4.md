# Protocol v4: which alliances can run on self-interest alone?

**WITHDRAWN before freezing. No decision seed was run.** Kept as a record.

Reason: section 2 is wrong for this model. It takes the margin as a necessary condition because costs are Lipschitz in the type. That is not enough: with private demand the cost has a kink at the true demand, so expected gains are not pinned down by
truth-telling alone, and groups with a negative margin can still be self-running. `experiments/v4_counterexample.py` shows it for two plants and one period: the margin asks for a subsidy of about 34, while the least subsidy over all interim
payment rules (linear programme on a grid of types) is about -34, the full saving. The condition is valid when the private type is a cost rate, because costs are then linear in it.
All test-seed numbers quoted in section 6 rest on the wrong condition and must not be used.

## 1. Question

Plants share machine hours and may pay each other. Each plant has private information about its own demand. A group is **self-running** if there are payment rules under which
(a) telling the truth is best for each member, (b) staying is best for each member at every later moment, (c) no outside money is needed on average, and (d) the group's full saving is reached.
Question: which groups are self-running, does this change whom one should ally with, and do setups matter?

## 2. Condition

Types. Before signing, plant i privately knows theta_i, uniform on [1-a, 1+a], independent across plants. Later demand shocks are independent of theta.
Alone, plant i has least expected cost V_i(theta_i). Group A has least total expected cost W_A(theta), with hours shared freely inside the group. Saving: G_A(theta) = sum_i V_i(theta_i) - W_A(theta) >= 0.

Test for a group with n members (Skrzypacz and Toikka 2015, Proposition 1', 10.1257/mic.20140173; static version Makowski and Mezzetti 1994):

    margin(A) = sum_i min over x of E[G_A | theta_i = x]  -  (n-1) E[G_A]  >= 0.

Why it applies here (argument, not yet a written proof):
- *Outside option.* It is V_i(theta_i), not zero, but it depends on i's own type only. In any rule that reaches the full saving, i's expected gain over working alone is E[G_A | theta_i] minus a constant. Costs are Lipschitz in theta and
  types form an interval, so this holds for every such rule. The constants can be at most the minima above, and paying everyone the full saving costs (n-1) E[G_A] more than there is.
- *Leaving later with stock.* Under the marginal-contribution rule (Bergemann and Valimaki 2010, 10.3982/ECTA7260) member i's cost to go at node n with stocks s is W_A(n,s) - W_{A-i}(n,s_{-i}). This is at most V_i(n,s_i), because
  the group can always split into i and the rest. So nobody gains by leaving at any node, whatever stock they hold; the signing fee is paid at the start. The condition at signing is then the only one.
- *Who sees later shocks.* The condition is necessary even if later shocks are public, and enough even if they are private, given independence.

Not covered: budget balance in every single scenario (only on average), groups of members that leave together, correlated types. If a group fails, a rule that gives up part of the saving may still work; this is not computed.

## 3. Model

Tree: 4 periods, 1, 2, 4, 4 nodes, equal branching when entering periods 2 and 3. Plant i at node n: setup y, production x, overtime o, stock I, backlog B, hours lent and borrowed.
Costs and constraints as in protocol v3 section 2 (f y + v x + c_o o + h I + b B, b_T in the last period, w per hour lent), hours lent and borrowed balance inside the group at each node. Leaving constraints are not in this model.

Data as in protocol v3 section 3 with N = 4 plants: mu ~ U(50,150); season U(0.7,1.3) per plant and period; d_i(n) = mu_i season_i(t) max(0, theta_i + cv eps_i(n)), eps ~ N(0,1), cv = 0.3; tau = 0.1 mu; K = (mu+tau)/U(0.8,1.1);
TBO ~ U(1,3), f = kappa TBO^2 mu/2; v=5, h=1, b=4, b_T=50, c_o=15, w=5. K, f, tau are public and do not depend on theta.

| case | setups | a |
|---|---|---|
| **main** | kappa = 1 | 0.2 |
| no setup | f = 0, tau = 0, K reduced by the main case's tau | 0.2 |
| high setup | kappa = 4 | 0.2 |
| less private | kappa = 1 | 0.1 |
| more private | kappa = 1 | 0.4 |

## 4. Computation

All 11 groups with at least two members out of 4 plants. Expectations over other members' types: 3-point Gauss-Legendre rule per member. The minimum over x: 17 equally spaced points on [1-a, 1+a] together with the three rule points.
V and W by MILP (HiGHS), gap 1e-5 of stand-alone cost. To save time the grid is screened: for a fixed setup pattern W is an LP, so the best LP value over the patterns found at nearby solved points is an upper bound on W and gives a lower bound on
E[G_A | x]. The point with the lowest bound is then solved exactly, and this repeats until the lowest point is an exact one. The result is the exact minimum over the grid up to the solver gap.
A group is *self-running* if its margin is above max(solver error, 5% of E[G_A]), *not self-running* if it is below minus that, and *undetermined* in between. All criteria are computed twice, with undetermined groups counted as not self-running and as self-running.
A group is *worth forming* if E[G_A] is at least 0.5% of the sum of E[V_i]. Numerical check on the first 5 decision seeds, main case, pairs only: 9 rule points and 33 points for x. It passes if at most 5% of the pairs change between self-running and not self-running; moves into or out of undetermined are reported.

Choice of alliances: split the 4 plants into groups. Best split without the condition is always all four together, since nothing charges for size. Best self-running split: largest total E[G] over the 15 splits whose groups of two or more are all self-running.

## 5. Decision rule (main case)

- **D1 (the condition bites)**: between 20% and 80% of the groups worth forming are self-running.
- **D2 (it changes the choice)**: the best self-running split is not the group of four in at least 25% of the instances where that group is worth forming, and in at least 25% of them it contains some alliance.
- **D3 (who, not only how many)**: in at least 25% of the instances, of the pairs worth forming some are self-running and some are not, or the same holds for the triples.
- **D4 (setups matter)**: the share of self-running groups, among groups worth forming in both cases, differs by at least 10 percentage points between the main case and no setup. Both directions are of interest.

**GO**: D1, D2 and D3. With D4 the paper is about setups; without D4 it is about alliance choice only and the case for a lot-sizing paper is weak. **NO-GO**: otherwise. If the two ways of counting undetermined groups give different answers, or the numerical check fails, the verdict is INCONCLUSIVE.
If D1 to D3 fail in the main case but hold at a = 0.1 or 0.4, the verdict stays NO-GO and this is reported.

Reported as well: saving lost by the best self-running split compared with all four together; margins by group size; all five cases.

## 6. Runs

Seeds 300..339 (40 instances) for the main case and no setup; seeds 300..309 for the other three cases, which do not decide anything. At least 30 complete instances are needed. A solve that hits 60 s keeps its bounds and enters through the error. No change of thresholds or parameters after a decision seed is solved.

What the test seeds 0..4 showed before freezing. With the first design (minimum over 5 points, 1% band) 10 of 60 pairs changed sign on a finer grid, so the grid and the band were changed. Seen at that stage: D1 58%, D2 fails (one of five
instances), D3 holds, D4 fails (2 points); with high setups every group was self-running. The thresholds of section 5 were not changed.

Frozen: not yet.
