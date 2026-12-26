# Protocol v3: do large lots break alliances that must be fixed, fair and free to leave?

Pilot. Status: frozen, see the end of section 5. Seeds 0..4 are for tests and timing only.

## 1. Question

Plants lend machine hours to each other and are repaid in hours, never in money. The alliance is signed once. Three
requirements:

1. **Fixed**: the partner and the rules do not change when new demand appears; only the hours lent react to demand.
2. **Durable**: for every demand history in the planning set, no plant gains by leaving, taking its stock with it.
3. **Fair**: both plants save a similar share of their own stand-alone cost.

A high setup cost leads to large lots. A plant that borrows hours for a large lot holds stock for several periods and can do
without its partner. A high setup cost may also raise the gain from helping each other. Which effect is stronger is open.

Tier 1 (this protocol): one pair, setup cost varied, everything else equal. Tier 2 (only after tier 1): several plants and
products, partner choice, debt cap and repayment deadline, setups on the partner's machine, sunk preparation, storage limits.

The market with an endogenous spread of protocols v1 and v2 is dropped. The outside option is ordinary overtime.

## 2. Model (one pair of plants)

Scenario tree with nodes n, probability p(n), parent a(n), period t(n). T = 6; every node branches in two, with equal
probability, when moving into period 3 and into period 5 (periods 1..6). Nodes: 1, 1, 2, 2, 4, 4 = 14.

Plant i at node n: setup y in {0,1}, production x >= 0, overtime o >= 0, stock I >= 0, backlog B >= 0, hours lent
g_ij(n) >= 0. Net stock s = I - B, zero before period 1.

- s_i(n) = s_i(a(n)) + x_i(n) - d_i(n)
- x_i(n) + tau_i y_i(n) + sum_j g_ij(n) <= K_i + o_i(n) + sum_j g_ji(n);  x_i(n) <= M_i(n) y_i(n)
- stage cost c_i(n) = f_i y + v x + c_o o + h I + b B (b_T instead of b in period T) + w sum_j g_ij(n)

The lender pays w per hour lent (crew, energy) and gets no money. Unused hours have no other value.
Expected remaining cost: C_i(n) = c_i(n) + sum over children m of p(m)/p(n) C_i(m).

**Leaving.** V_i(n, s) is the least expected cost from node n on, alone, starting with net stock s = s_i(a(n)). A plant can
leave at any node after seeing demand and before lending. It keeps its stock and gets no more hours.

**Repetition.** The six-period plan is repeated. gamma >= 0 is the weight of future cycles (gamma = beta/(1-beta) for discount factor
beta per cycle). A plant that leaves loses its future gains. Staying at node n is rational for i if

    C_i(n) <= V_i(n, s_i(a(n))) + delta V_i(root, 0) + gamma (V_i(root, 0) - C_i(root))        for all i and all n other than the root.

At the root, C_i(root) <= V_i(root, 0). delta is a small one-off cost of leaving, 0.1% of a cycle's stand-alone cost. It is needed because the
exact optimum can jump: on a test pair S was 0 at delta = 0 and more than half of S_IR for a tolerance of about 0.02%. delta = 0 and 1% are
reported beside the main value. The tree is the planning set: the constraint holds at every node, whatever its
probability. Costs are expectations over the tree.

**Fairness.** r_i = (V_i(root,0) - C_i(root)) / V_i(root,0). Fair at level phi in [0,1]: r_i >= phi r_j and r_j >= phi r_i.

The pair's surplus S is the sum over both plants of V_i(root,0) - C_i(root), maximised under:

| arm | constraints |
|---|---|
| IR | root constraint only: full commitment, no money |
| STAY | leaving constraint at every node |
| CAP | as STAY, but a leaver keeps no more stock than its own stand-alone plan would hold at that node: max{V_i(n, s), V_i(n, min(s, max(s0_i(a(n)), 0)))}, so CAP relaxes STAY |
| AVG | leaving constraint only on average over the nodes of each period (weights p) |
| FAIR | as STAY, plus fairness with phi = 0.8 |

## 3. Data

N = 6 plants, pairs (1,2), (3,4), (5,6). mu ~ U(50,150); season U(0.7,1.3) per plant and period; d = max(0, mu season (1 + cv eps)) with
eps ~ N(0,1) per plant and node; tau = 0.1 mu; K = (mu + tau)/U(0.8,1.1); TBO ~ U(1,3), f = kappa TBO^2 mu/2; v = 5, h = 1, b = 4, b_T = 50,
c_o = 15, w = 5, cv = 0.3.

Setup multiplier kappa in {0.25, 0.5, 1, 2, 4}, same random numbers for all kappa. gamma in {0.5, 1, 2, 4, 8}.

## 4. Measures, per pair

- kept share A(kappa, gamma, arm) = S_arm / S_IR.
- durability threshold g*(kappa, arm): smallest gamma in the grid with A >= 50%; 16 if there is none. A lower value means more durable.
- average lot size (production per setup) and largest hour debt of the plans.
- breakage of AVG: largest violation of the leaving constraint (including the delta and gamma terms) at any node, divided by the larger of the two
  V_i(root,0).
- S values are incumbents. If a solve stops at the time limit with a gap above 5% of S_IR, the pair is left out of the criterion that uses it.

A pair counts if S_IR >= 0.5% of the sum of V at every kappa. The number of pairs left out is reported.

## 5. Decision rule

Seeds 200..229, 90 pairs. (60 pairs in the first draft; raised because about half of the test pairs have S_IR below the counting limit.)

What the test seeds 0 and 1 showed before freezing (first with code that approximated V, then again with exact V): S_IR rises strongly with kappa and STAY keeps nearly all of it at kappa = 4, so they point to
REVERSE. The criteria were left as they were.

- **C1 (lots matter)**: g*(4, STAY) > g*(0.25, STAY) in at least 60% of counted pairs and < in at most 15%.
- **C2 (stock is the reason)**: at kappa = 4 there is one gamma where A(CAP) - A(STAY) >= 10 points in at least half of the counted pairs.
- **C3 (every history matters)**: at kappa = 1 there is one gamma where AVG breaks by >= 1% in at least half of the counted pairs.
- **C4 (fairness matters)**: at kappa = 1 there is one gamma where S_FAIR <= 0.95 S_STAY in at least 25% of the counted pairs with S_STAY > 1% of S_IR;
  the loss must also exceed 1% of S_IR, because the solver gap is 0.5% of S_IR.

**GO**: C1 and C2. **REVERSE**: C1 holds with the two setup levels exchanged; reported as such, the direction is then decided anew.
**NO-GO**: anything else. C3 and C4 do not decide GO; a requirement whose test fails is reported as having no effect in tier 1.
At least 30 counted pairs with usable solves for C1 are needed, otherwise the pilot is inconclusive. No threshold or parameter changes after a decision seed is solved.
Runs: all arms at kappa 0.25, 1, 4; IR and STAY at 0.5, 2; delta 0 and 1% for STAY at 0.25 and 4. If C1 gives a different verdict at delta = 0 or 1%,
this is stated next to the verdict.

Frozen 2026-12-26, before any seed >= 200 was solved.

## 6. Known limits

Pairs only; one generator; the planning set is a small tree, so nothing is claimed for demand outside it; repetition with the same data in each cycle; a plant that leaves is alone for ever; the plan maximises joint
surplus, so the split between the two is an outcome. Dynamic stability with stock and money is known
(Toriello and Uhan 2014, 10.1016/j.orl.2013.12.005, full text read); barter of capacity between two service firms is known (Hu and
Caldentey 2023, 10.1287/msom.2023.1203, abstract only).
