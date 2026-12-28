# Novelty check v9: "setups trap the industry in a bad stable alliance structure"

Claim checked: with setup costs an industry can be stuck in a stable alliance structure that costs clearly more than another stable one.

| Work | What it has | Difference | Read |
|---|---|---|---|
| Immorlica, Markakis, Piliouras (2010), Coalition formation and price of anarchy in Cournot oligopolies, 10.1007/978-3-642-17572-5_22 | Partitions stable against merging, splitting and moving; blocks affect each other through the market price; bounds the welfare of the *worst stable partition* against the optimum | Identical firms, no setups, no capacity, no production planning; does not separate the effect of the price reaction | sections 1 to 3, most proofs |
| Chau, Elbassioni (2018), Quantifying inefficiency of fair cost-sharing mechanisms for sharing economy, 10.1109/TCNS.2017.2763747 | Worst stable partition against the optimum, block size at most K, general costs; bounds such as log K | Outsiders do not matter; fixed sharing rules | sections 1 to 3 (preprint) |
| McLaren (2000), "Globalization" and vertical structure, 10.1257/aer.90.5.1239 | Integration thins the input market, hurts the others and gives multiple equilibria | Vertical integration, no production planning; details unknown | **abstract only, from a search summary; must be read** |
| Razghandi, Amoozad Mahdiraji, Mehregan, Garza-Reyes (2026), Optimal coalition structures in supply chains: a cooperative game approach to economic lot-sizing in emerging markets, 10.1007/s12063-026-00616-w | Cheapest deviation-stable coalition structure with ordering costs, by a two-phase integer programme | Search summary mentions neither a market price nor the worst structure | **search summary only; must be read** |
| Singhal, Kavitha, Nair (2023), On the ubiquity of duopolies in constant sum congestion games, arXiv 2304.12902 | Pooling with economies of scale; blocks compete for a fixed market; stability against merging and splitting | Total payoff is constant, so no structure is worse than another for the industry | sections 1 to 4 |
| Sultana, Kavitha (2024), Cooperate or compete, arXiv 2410.06797 | Several stable partitions, coordination cost, outsiders matter | Loss of the worst one not measured | most of it |
| Hoefer (n.d. on the copy read), Competitive cost sharing with economies of scale; DOI: TODO | Fixed plus concave costs; prices of anarchy and stability grow with economies of scale | Players buy resources; no blocks | all |
| Apt, Witzel (2009), A generic approach to coalition formation, 10.1142/S0219198909002352 | When merge and split sequences end in a unique partition | Conditions for uniqueness, no costs | abstract |

## Our own test of the claim

`experiments/trap_decomposition.py`; mean over nine cells per instance of the cost of the worst stable partition, relative to the cheapest partition. "Frozen": the spread does not react to alliances, and cost is what the firms pay.
"Redivide": two alliances may also redistribute their members in any way, not only merge or split.

| | reacts, merge/split | reacts, redivide | frozen, merge/split | frozen, redivide |
|---|---|---|---|---|
| 10 firms, setups (seeds 0, 1) | 4.82% | **2.69%** | 2.55% | **0.29%** |
| 6 firms, setups (seeds 0-3) | 3.54% | 1.42% | 1.71% | 0.20% |
| 6 firms, no setups (seeds 0-3) | 0.38% | 0.23% | 0.21% | 0.01% |
| 6 firms, setup cost x4 (seeds 0-3) | 3.77% | 2.83% | 0.74% | 0.08% |

Relative to the distance between the cheapest and the dearest of all partitions, the second column is 14% with setups and 12% without (6 firms, seeds 0-3); with setup cost x4 it is 17%.
In one of the 108 base cells with 6 firms no partition is stable when redivision is allowed; it is left out of that mean (all 12 seeds: `results/trap_decomposition/summary.txt`).

- **The claim as worded is not supported.** Setups raise the money at stake. They hardly change how far, in relative terms, the worst stable partition is from the cheapest.
- With merging and splitting only, about half of the loss is there even when the market does not react: it comes from the narrow set of moves, not from the market.
- When alliances may redivide, almost all the remaining loss disappears if the spread is frozen. The reaction of the market is what sustains it. This is the question in the title.
- If the spread is frozen the cheapest partition is always stable (0.00% in every cell, as it must be: every move that pays lowers the total). When the spread reacts, even the best stable partition costs 0.8% more (10 firms, redivide).

## Verdict

- Not new: measuring the worst stable partition; doing so with price effects between blocks; multiple outcomes because integration thins a market.
- Not found: the loss split into the part caused by the drained market and the part caused by limited moves; any such measurement with stochastic lot-sizing.
- Proposed main claim instead: *when alliances drain the market they trade in, the industry can settle in stable structures that cost several per cent too much; if the price did not react, almost all of that loss would vanish. Setups make the stakes large.*

## Limits

Two instances with 10 firms, exploration seeds. The merge/split column agrees with the certified search in all 18 cells with 10 firms (to 1e-15); the other columns share its code but have no independent check. Web search and alphaXiv only.
