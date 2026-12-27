# Novelty check v8: computing the best and the worst stable partition

Checked: an exact method for the cheapest and the dearest stable partition when (a) block values are stochastic lot-sizing problems, (b) blocks affect each other through a market price, (c) stability covers merging and splitting.

| Work | What it has | Difference | Read |
|---|---|---|---|
| Lee, Hildebrand, Buyuktahtakin (2026), Cooperative integer programming games, arXiv 2609.11116 | Values from integer programmes; optimal stable partition by cuts; block values computed only when needed (766 of about 10^9 at 30 players) | States that values do not depend on outsiders, and that stability "guards against fission" but "does not guard against fusion". Best only, not worst. Knapsack games. | sections 1, 2 and part of 3; rest by keyword |
| Hao, Lee, Hildebrand, Michini (2026), Computing equilibria in integer programming games with shared constraints, arXiv 2610.04279 | Conditional equilibrium inequalities, switched on by an affine term; optimises a linear objective over pure equilibria | Single-player deviations, no blocks | sections 1 and part of 2 |
| Dragotto, Scatamacchia (2023), The Zero Regrets Algorithm, 10.1287/ijoc.2022.0282 | Integer programming over pure Nash equilibria | Same | as described in the previous work |
| Oner, Kuyzu (2021), Core stable coalition selection, 10.1016/j.tre.2021.102447 | Branch-and-cut-and-price with NP-hard values | Selects one coalition; several coalitions left as future work | section 3.2 and keyword search |
| Guajardo, Ronnqvist (2015) | Choose the coalition structure in collaborative logistics | Per Lee et al., stability is assessed for each candidate structure | cited in the works above only; DOI: TODO |
| Pepin (2022), master's thesis, Universite de Montreal, 10.71781/10604 | Integer programming representation of *symmetrical* partition function games; selects a stable partition | Title says symmetrical; no lot-sizing seen | abstract, from a search summary |
| Rahwan, Michalak, Wooldridge, Jennings (2012), 10.1016/j.artint.2012.03.007 | Optimal partition with positive or negative externalities | Optimal partition; abstract does not mention stability | abstract |
| Kwon et al. (2026), 10.2139/ssrn.6923014 | Partition function game with integer programmes | See v6 | see v6 |

## Verdict

- Not new: integer programmes over stable partitions; computing block values only when needed; conditional equilibrium inequalities; best and worst equilibrium as a question.
- Not found: the combination (a) + (b) + (c), the result that all stability conditions become volume caps when blocks interact through a price (`theory/stable_range.md`), and certified *worst* stable partitions with externalities.
- The proposition has a three-line proof. It is a tool, not a main theorem.
- The group behind the first two works is very active and close. Speed matters.

## Limits

OpenAlex, web search and alphaXiv only. "Not found" is not proof of absence. The thesis and the articles marked abstract must be read before any claim in the paper.
