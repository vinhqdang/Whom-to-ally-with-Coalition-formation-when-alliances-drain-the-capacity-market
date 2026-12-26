# Lee, Hildebrand, Büyüktahtakın (2026). Cooperative Integer Programming Games: Core Stability and Optimal Coalition Structures. arXiv:2609.11116v1

## 1. Problem, model, solution concept
- CIPG (Def. 1): each coalition value V(c) is the optimum of a pooled integer program.
- Instance studied (§2.1, eq. 5): knapsack. Members pool budgets; a parameter α caps joint use of common items.
- Solution concepts: optimal coalition structure (OCS) and SCS, where each block is in the core of its own restricted game (§1; Aumann–Drèze). OSCS = SCS of maximal total payoff. Only fission is blocked, not merging.
- Characteristic function form: "a coalition acts in isolation: what it achieves is unaffected by how the remaining players arrange themselves, and no resource is contested between two coalitions of the same partition" (§2).

## 2. Main results
- Prop. 1: full pooling (α = 1) gives superadditivity. §2.2(ii): α < 1 can break it. Ex. EC.1: not convex.
- Prop. 2: aggregated and disaggregated OCS formulations have the same integer points; the disaggregated LP is tighter.
- Prop. 3, Thm. 1: gated stability inequalities (8); "an exact extended formulation for SCS payoffs". Prop. 4: an SCS always exists.
- Props. 5–6: lifted cuts (11) valid and pointwise dominating (8). Prop. 7: single-level separation MIP (13).
- Prop. 8: warm start is SCS-feasible. EC.4 (Props. EC.1–EC.4, Cor. EC.1): complexity.
- Remark EC.3: under the coalition structure core every stable structure would already be optimal.

## 3. Algorithm, instances, sizes, run times
- Lazy-constraint branch and cut (Alg. 1, enumeration for |c| ≤ 9, separation MIP above); warm start by greedy merging then set partitioning over a pool of core-feasible coalitions (Alg. 2, eq. 14); Alg. 3 combines them.
- Instances (§5): |R| = 50 items, availability 0.5, capacity ratio 0.3, n = 2..30, α ∈ {0.5, 1}, one instance per (n, α). Gurobi 13, 24-core CPU. Limits 1800 s (n ≤ 20), 3600 s (n ≥ 22).
- OSCS certified up to n = 16 (e.g. 74 s at α = 0.5; 1800 s at α = 1). From n = 18 nothing certifies (Table 3).
- n = 30: gaps 0.94% (α = 0.5) and 0.05% (α = 1); 766 of about 1.07e9 coalition values evaluated at α = 0.5 (§5.4, Table EC.2).
- OCS without stability: n = 30, α = 1 solved in 1.6 s (disaggregated); α = 0.5 times out at 0.75% gap (Table 2).

## 4. Prices, externalities, welfare
- No market, price or spread. No externalities between coalitions (§2, quoted above).
- Only welfare loss is the cost of requiring stability (§5.3): 5,609 → 5,606 at n = 8, α = 1; "Stability is free at α = 0.5" on instances solved to optimality. A three-player example loses nearly 17%.
- No result that permitting cooperation can lower total welfare.

## 5. Overlap with the present work
Overlap:
- Coalition values defined by integer programs with pooled resource constraints (analogue of pooling machine hours).
- Choosing the partition; set partitioning over a coalition pool (eq. 14, heuristic only, fixed pool).
- Caching of coalition values shared between heuristic and solver (§5).

Not contained (checked §1–6, EC.1–EC.7):
- Lot sizing, stochasticity, external buy/sell, netting.
- Endogenous prices or equilibrium.
- Netting-gain bounds, or any "no spread, no gain" statement.
- Column generation or pricing; §5.5 says closing gaps at scale "calls for decomposition or branch-and-price".
- Column reuse across a price parameter.
- An additive bound that prunes coalitions from the partition search (the nearest item is redundancy of decomposable subsets in stability cuts, end of EC.3).

## 6. Closest works it cites
- Owen (1975), linear production games; Granot (1986), generalized linear production.
- Guajardo and Rönnqvist (2015), coalition structure in collaborative logistics.
- Göthe-Lundgren et al. (1996), vehicle routing game with constraint generation.
- Caprara and Letchford (2010), integer minimization games.
- Kóczy (2018), partition function form games; Aumann and Drèze (1974).
- Sandholm et al. (1999), Rahwan et al. (2015), coalition structure generation.
