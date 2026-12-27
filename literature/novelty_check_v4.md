# Novelty check: signed-once, durable and fair alliances

Date of search: 2026-12-26. A targeted check, not a systematic review.

**Question tested.** Whom should a plant ally with, and under which rules for lending hours, so that the alliance is signed once,
no plant wants to leave under any demand history, and both save a similar share?

## 1. Answer

**The question as such is not new.** Economics has studied it since the 1980s under the names *limited commitment* and *self-enforcing risk
sharing*. Each building block exists: a leaving constraint in every state, a leaver who keeps its stock, a penalty for leaving,
the choice of partner, and groups that must resist subgroups. Our constraint in `protocol_v3.md`, section 2, is of that type and must be credited to it.

**What we did not find** is this constraint in production planning with setups, where the value of leaving is itself a lot-sizing problem, or an
exact optimisation method for choosing the alliances under it. That gap is real as far as this search goes, but it is a combination
of known parts. It carries a paper only with a theorem or an algorithm that the setups make necessary.

## 2. Closest works

| Work | Read | What it takes away | What it leaves |
|---|---|---|---|
| Gierlinger, Laczó, "Matching to Share Risk without Commitment", *Econ. J.* 128(613), 2003-2031, 10.1111/ecoj.12490 | abstract, introduction, model of the accepted version | **Who pairs with whom when either side can quit in any state.** Partner chosen once, transfers react to shocks, stable matching | two-sided, exogenous income, no stock, no production, agents differ only in risk aversion; small algorithm for sorting |
| Ligon, Thomas, Worrall, "Informal Insurance Arrangements with Limited Commitment", *Rev. Econ. Stud.* 69(1), 209-244, 10.1111/1467-937x.00204 | introduction, model and section 5 of the 1997 working paper | leaving constraint at every date and state; loss of future gains plus a direct penalty (our gamma and delta) | convex preferences, no production |
| Ligon, Thomas, Worrall, "Mutual Insurance, Individual Savings, and Limited Commitment", *Rev. Econ. Dyn.* 3(2), 216-246, 10.1006/redy.1999.0081 | bibliographic record only; its idea as in section 5 of the 1997 paper | **value of leaving depends on own stock**; stock can destroy cooperation. The 1997 paper notes that the constraint set becomes nonconvex | linear storage, no setups |
| Ábrahám, Laczó, "Efficient Risk Sharing with Limited Commitment and Storage", *Rev. Econ. Stud.* 85, 1389-1424, 10.1093/restud/rdx061 | abstract and start of the 2013 version | common stock against own stock | as above |
| Genicot, Ray, "Group Formation in Risk-Sharing Arrangements", *Rev. Econ. Stud.* 70(1), 87-113, 10.1111/1467-937x.00238 | sections 1 and 2 in part | group formation when **subgroups** can leave; stable groups have bounded size; more need for insurance can lower sharing | identical agents, no stock |
| Hu, Caldentey, "Trust and Reciprocity in Firms' Capacity Sharing", *Manuf. Serv. Oper. Manag.* 25(4), 1436-1450, 10.1287/msom.2023.1203 | **abstract only** | capacity for capacity, no money, two firms, self-enforcing | service firms, hidden information, no stock, no setups, no partner choice |
| Chen, Chen, Qian, "Incentivizing Resource Pooling", *Manage. Sci.* 72(8), 6454-6471, 10.1287/mnsc.2023.03550 | abstract, start of 2023 version | tokens earned by helping, spent on help | queues, many servers, no planning |
| Xu, Veinott, "Sequential stochastic core of a cooperative stochastic programming game", *Oper. Res. Lett.* 41(5), 430-435, 10.1016/j.orl.2013.05.001 | **abstract only** | no subset gains by leaving in any period, whatever was observed | dual prices, money, linear activities, grand coalition |
| Parilina, Zaccour, "Node-consistent core for games played over event trees", *Automatica* 53, 304-311, 10.1016/j.automatica.2015.01.007; and *EJOR* 313(3), 1200-1216, 10.1016/j.ejor.2023.10.016 | **abstracts only**; introduction of a companion report (G-2016-14) | staying is rational **at every node of an event tree** | side payments, no integers, grand coalition |
| Toriello, Uhan, *Oper. Res. Lett.* 42(1), 82-84, 10.1016/j.orl.2013.12.005 | full text (earlier) | lot-sizing, players leave with their stock | money, deterministic demand, always stable |
| Lamas, Chevalier, "Jumping the hurdles for collaboration: fairness in operations pooling in the absence of transfer payments", CORE Discussion Paper 2013/73 (no DOI) | **abstract only** | fairness in pooled operations without money, with uncertainty | whether firms may leave later: TODO, full text not reachable |
| Wang, Lu, Liu, Wu, "Cost allocation in a robust two-stage resource allocation game: Fairness and robustness", *Transp. Res. E* 207, 104633, 10.1016/j.tre.2025.104633 (a corrigendum exists: 10.1016/j.tre.2026.104680) | **abstract only** | robust and fair together, constraint generation | cost shares in money, grand coalition, two stages |
| Razghandi, Amoozad Mahdiraji, Mehregan, Garza-Reyes, *Oper. Manag. Res.* 19(3), 51, 10.1007/s12063-026-00616-w | **abstract only** (download failed again) | coalition structure for lot-sizing with least core in one MILP | treatment of uncertainty: TODO |
| Blom, Smeulders, Spieksma, "Rejection-proof mechanisms for multi-agent kidney exchange", *Games Econ. Behav.* 143, 25-50, 10.1016/j.geb.2023.10.015 | section 4 of arXiv:2206.11525 | **integer programme whose constraints contain each agent's best rejection**; Sigma-2-p complete; row generation | static, no stock; the right-hand side depends on the joint plan |
| Guan, "Stochastic lot-sizing with backlogging: computational complexity analysis", *J. Global Optim.* 49(4), 651-678, 10.1007/s10898-010-9555-3 | sections 1 and 4 in part, short preprint version | **shape of the value of leaving**: piecewise linear on any scenario tree, convex breakpoints are demand sums minus capacities, O(n^2 T log n) for constant capacity | one plant; no overtime or setup time; no cooperation |
| Martínez Mori, Toriello, "Linear Production Games with Non-transferable Utilities", arXiv:2506.05251 | main pages | cutting planes for core constraints without money | linear, static; they name integer variables as an open extension |

## 3. Claims

Not claimable: durable alliances as an idea; leaving with stock; a small leaving penalty that rescues cooperation; partner choice without commitment;
"holds in every scenario"; fairness without money; constraint generation for deviations. Also expected from this literature: larger gains make an alliance
more durable, which is the main pattern of our pilot.

Possible, each still to be proven or tested:

1. **Model.** First alliance-formation model for lot-sizing in which leaving is allowed at every node and the value of leaving is a stochastic
   lot-sizing problem in the plant's own stock. Not found in this search.
2. **Structure.** In our model the value of leaving depends only on the plant's own stock, not on the rest of the joint plan. That value function is known from Guan (row above). It can be
   computed exactly before the joint problem is solved, so the bilevel problem becomes one MILP (done for pairs in `src/ally/stay.py`). Conjecture: this avoids the
   complexity jump found by Blom et al. for a plant leaving alone. When subgroups can leave, their value depends on several stocks and the argument fails.
3. **Algorithm.** Column generation over alliances with a pricing problem that contains these leaving constraints.
4. **What setups change.** With setups the best surplus can jump when the leaving cost changes slightly (seen on a test pair and in the pilot medians).
   Convex models have no setups to cause this, but whether they show similar jumps was not checked. A characterisation would be the strongest result.
5. **Cost of durable, and of durable and fair**, against full commitment, with bounds. Bounds not searched for yet.

## 4. Consequences

- The introduction must start from limited commitment and say that we bring it to production planning.
- Suggested question: *how can a firm compute, exactly, production alliances that need no enforcement, when leaving is itself a lot-sizing problem?*
- Before a full model: prove or refute item 2 (complexity) and item 4 (jumps) on the pair model. If both fail, the paper is an application of known ideas.

## 5. Limits of this check

- English only; web search, OpenAlex and an arXiv-centred index. OpenAlex citations of the two Ligon et al. papers and of Genicot and Ray, filtered by
  terms such as inventory, capacity, supply chain, lot-sizing and integer programming, gave no production-planning paper. The filter reads titles
  and abstracts only.
- Full text still needed: Hu and Caldentey; Lamas and Chevalier; Razghandi et al.; Xu and Veinott; Wang et al.
- Not searched: relational contracts in operations beyond one query, airline and shipping slot exchange, blood and spare-parts sharing.
