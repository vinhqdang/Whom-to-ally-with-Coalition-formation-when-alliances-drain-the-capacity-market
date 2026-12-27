# Novelty check v7: do alliances drain or feed the market?

Checked claims (`theory/two_forces.tex`, `theory/setups_feed.tex`):

1. The gross gain of an alliance equals the traded volume it has withdrawn, accumulated over the spread.
2. An alliance that raises the spread can hold although it wastes real cost; one that lowers it can fail although it saves real cost. For fixed plans a pair is held most strongly at an
   intermediate outside volume.
3. Setups can turn an alliance from draining the market to feeding it.

## Answer

| Claim | Verdict |
|---|---|
| 1 | Envelope theorem plus subadditivity. A lemma, not a contribution. |
| 2, principle | **Not new.** Known for mergers (Farrell and Shapiro) and for coalitions with externalities (Yi). Must be cited as the basis. |
| 2, single peak in outside volume, and the size of the price-taking error | Not found. Small result, tied to average-cost pricing. |
| 3 | **Not found.** The strongest candidate. The general idea that pooling can raise volume and that this hurts or helps others is known in inventory pooling, so the claim must be about setups. |

## Closest works

| Work | What it has | What we did not find in it | Read |
|---|---|---|---|
| Farrell, Shapiro (1990), Horizontal mergers: an equilibrium analysis, *American Economic Review* 80(1), 107-126, DOI: TODO | Welfare change minus private gain equals the net external effect (eq. 16). Prop. 4: firms have excessive incentives to transfer capital iff their joint share exceeds a weighted sum of the others' shares; a footnote says the comparisons reverse when a merger lowers price. Prop. 6: one merger makes others more profitable (linear demand, quadratic costs). | A market used to trade inputs both ways, leaving an alliance, setups (fixed costs appear only as an unobserved term) | 1988 working paper, scanned, by OCR: introduction, sections 4 (part), 7, 8, 9; not the published version |
| Yi (1997), Stable coalition structures with externalities, 10.1006/game.1997.0567 | "The sign of external effects of coalition formation provides a useful organizing principle". Conditions N.1 (every merger hurts outsiders) and P.1 (every merger helps them); stable structures compared under three formation rules. Examples: research coalitions, customs unions; output cartels, public goods. | Each model has one sign for all mergers: no switching within a model. Firms are identical, no side payments, no production planning or setups. The paper leaves different firms as future work. | main text (sections 1 to 6, appendix A) |
| McLaren (2000), "Globalization" and vertical structure, 10.1257/aer.90.5.1239 | Integration thins the input market, hurts others, and integration decisions reinforce each other | Cases where integration adds volume (abstract does not mention any) | abstract |
| Almeida, Wolfenzon (2006), Should business groups be dismantled?, 10.1016/j.jfineco.2005.02.001 | Efficient internal markets can make external finance harder for other firms | Setups; stability of groups (abstract does not mention them) | abstract, from search results |
| Abada, Ehrenmann, Lambin (2020), The snowball effect of energy communities, 10.1016/j.enpol.2020.111597 | Communities raise the grid tariff through fixed-cost recovery, and this makes more communities form | Lower tariffs caused by communities; setups | working paper: section 2 and parts of 3 |
| Dong, Rudi (2004), Who benefits from transshipment?, 10.1287/mnsc.1040.0203 | Pooling changes orders and the wholesale price set by the manufacturer; retailers are often worse off | Coalitions among some of the firms, setups | abstract |
| Anupindi, Bassok (1999), Centralization of stocks, 10.1287/mnsc.45.2.178 | Centralised stocks can raise or lower the manufacturer's profit; threshold in market search | Same | abstract |
| Lee, Whang (2002), Impact of the secondary market, 10.1287/mnsc.48.6.719.189 | A resale market can raise or lower the manufacturer's total sales | Same | abstract |
| Yang, Schrage (2009), Conditions that cause risk pooling to increase inventory, 10.1016/j.ejor.2007.10.064 | Pooling can raise optimal total inventory, because demand is right skewed or substitution is partial. In one lost-sales example a fixed order cost makes this rarer, and they conclude that setup costs make it less likely. | No price reaction, no coalitions, no outsiders. The cause is the shape of demand; setups work in the opposite direction to our result, but on a different quantity (stock held, not volume traded). | full text |
| Kwon et al. (2026), 10.2139/ssrn.6923014 | Partition function game with integer programmes; capacity changes the coalition | See v6 | see v6 |

Lot-sizing games found so far (see v4 to v6; Razghandi et al. 2026, 10.1007/s12063-026-00616-w, abstract only) do not mention an outside market whose price reacts to the coalition.

## What can be claimed, if full reading confirms it

> In production with setups, whether an alliance hurts or helps outsiders is not a given of the market. It is decided by the setup plan. Without setups the sign cannot be positive for identical firms, nor, when all demand is
> met over two periods, for any firms; with setups it can, because pooled lots release setup hours.

On test instances 47 of 60 pairs feed the market at some spread with setups and none without. A reviewer will say that this is "a merger with synergies lowers the price". The answer must rest on the
difference: the saving in setups alone does not decide the sign. The same pair drains the market at one spread and feeds it at another.

## Risks

- Theorems on pairs and two periods are short. The paper needs a result for larger alliances or an algorithm, and evidence that the sign matters in equilibrium: so far the spread fell in 135 of 840 pair cases (16%),
  over scales of the outside market chosen for exploration.
- Dong and Rudi, and Anupindi and Bassok, are the likeliest to contain a similar mechanism and have not been read in full.

## Limits of this check

Web search and OpenAlex or Crossref only. No Scopus or Web of Science. "Not found" is not proof of absence. Chen et al. (2024), Capacity sharing between competing manufacturers, 10.1016/j.ijpe.2023.109107, could not be opened.
