# Protocol v3: is the best partner on paper the partner who stays?

Pilot. Status: DRAFT until the line "Frozen" appears at the end of section 5. Seeds 0..4 are for tests and timing only.

## 1. Question

Plants lend machine hours to each other and are repaid in hours, never in money. A plant that has received hours can
turn them into stock and walk away. Does this change whom a plant should ally with?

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

    C_i(n) <= V_i(n, s_i(a(n))) + gamma (V_i(root, 0) - C_i(root))        for all i, n.

At the root this gives C_i(root) <= V_i(root, 0). The pair's surplus S is the sum over both plants of V_i(root,0) - C_i(root).

| symbol | constraints |
|---|---|
| S_IR | only the root constraint: full commitment, no money ("on paper") |
| S_gamma | all constraints |
| naive plan | all constraints, but V_i is evaluated at the stock of i's own stand-alone plan, so the effect of the alliance on stock is ignored |

## 3. Data

N = 6 plants, all 15 pairs. mu ~ U(50,150); season U(0.7,1.3) per plant and period; d = max(0, mu season (1 + cv eps)) with eps ~ N(0,1) per
plant and node; tau = 0.1 mu; K = (mu + tau)/U(0.8,1.1); TBO ~ U(1,3), f = TBO^2 mu/2; v = 5, h = 1, b = 4, b_T = 50,
c_o = 15, w = 5, cv = 0.3. gamma in {0.5, 1, 2, 4, 8}.

Secondary runs, reported only: w = 1; w = 10; cv = 0.5.

## 4. Measures

For a seed, M_paper is the perfect matching (15 candidates) with the largest total S_IR, M_gamma the one with the largest total S_gamma.

- Regret R = 1 - S_gamma(M_paper) / S_gamma(M_gamma): what is lost by choosing partners on paper.
  Computed with solver bounds so that R is a lower bound (upper bound for M_paper, incumbent for M_gamma).
- Kept share A = S_gamma(M_gamma) / S_IR(M_paper).
- Inventory effect E for a pair: the largest violation of the true constraints by the naive plan, divided by S_IR.

## 5. Decision rule

Seeds 200..219.

- **C1**: for at least two adjacent gamma, R >= 10% in at least half of the seeds and median A >= 20%.
- **C2**: at the same gamma, E >= 5% in more than half of the pairs with S_IR > 0.

**GO**: C1 and C2. **NARROW**: C1 only; the result then is generic limited commitment and production adds little.
**NO-GO**: C1 fails. No threshold or parameter changes after a decision seed is solved.

## 6. Known limits

Pairs only; one generator; repetition with the same data in each cycle; a plant that leaves is alone for ever; the plan maximises joint
surplus, so the split between the two is an outcome. Dynamic stability with stock and money is known
(Toriello and Uhan 2014, 10.1016/j.orl.2013.12.005, full text read); barter of capacity between two service firms is known (Hu and
Caldentey 2023, 10.1287/msom.2023.1203, abstract only).
