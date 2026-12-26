# Novelty check: alliances that raise total cost by draining a market

Date of search: 2026-12-26. This is a targeted check, not a systematic review.

**Claim tested.** Coalitions that pay for their members can raise the total cost of all firms, because netting inside a
coalition removes volume over which an intermediary spreads a fixed cost, so the spread rises for everybody.

## 1. Answer

**The mechanism is not new.** Abada, Ehrenmann and Lambin (2020) already combine a coalition game, an optimal partition
restricted to stable coalitions, and a tariff that must recover a fixed cost, solved as an equilibrium between
the partition and the tariff. They also show that the equilibrium falls short of the welfare optimum. Kranton
(1996) has the general form: bilateral exchange thins the market, which makes bilateral exchange more attractive, and an
inefficient outcome can persist.

The paper cannot be sold as "first to show that profitable coalitions hurt the system through a cost-recovery price".
What we did not find elsewhere is narrower and is listed in section 4.

## 2. Closest works

### Abada, Ehrenmann, Lambin (2020) - highest overlap
Unintended consequences: The snowball effect of energy communities. *Energy Policy* 143, 111597.
DOI 10.1016/j.enpol.2020.111597. **Read: most of the 2018 working paper (EPRG 1812 / CWPE 1828), namely sections 1, 2, 3.3, 3.4,
4.3, 5, appendices D and E, and most of sections 3.1, 3.2, 4.1 and 4.2. The published version was not read and may differ.**

| Element | Theirs | Ours |
|---|---|---|
| Members | households in one building (2 buildings of 6) | any plants, up to 4 per alliance (N = 10, 14) |
| Value of a coalition | linear programme: solar, battery, shared connection | stochastic lot-sizing with setups (integer) |
| Cost of cooperating | proportional to number of pairs | same form |
| Partition | best partition into stable coalitions (nonempty core) | cost-minimising partition; LP-IP gap measures instability |
| Fixed cost | grid cost, exact recovery by one of three tariff parts | c0 per hour plus phi, recovered by the spread, capped |
| Price taking | coalitions do not anticipate the tariff | same |
| Equilibrium | Definition 4: partition optimal at tariff, tariff recovers cost | same structure |
| Existence, uniqueness | left open; "neither unique nor isolated" in general | existence follows from monotonicity (Tarski); all equilibria enclosed |
| Computation | enumerate all partitions, iterate | specialised branch and bound, lazy set partitioning, reuse over spreads |
| Welfare | compared with a planner's optimum; "prisoner's dilemma" | compared with *banning* alliances, and with a two-part tariff |

Their Table 3 reports welfare below the optimum under all three tariffs (98 to 581 against 941 euros per year with
coordination cost included). In the parts we read, welfare **without communities is not reported**, so whether communities
are worse than no communities is not answered there. Their per-connection tariff result already contains the message of our
benchmark: recovering the fixed cost by a charge unrelated to usage avoids most of the loss.

### Kranton (1996)
Reciprocal Exchange: A Self-Sustaining System. *American Economic Review* 86(4), 830-851. No DOI verified
(TODO); JSTOR 2118307. **Read: abstract, introduction, sections II and III in part.**
Proposition 1: market gains rise with market size. Proposition 2: gains from reciprocal exchange fall with market size.
Proposition 5: either mode can survive although the other is efficient. Search frictions, pairs only, no fixed cost, no
operations. This also covers the idea of our first question (two regimes, thin and thick market).

### Gautier, Jacqmin, Poudou (2025)
The energy community and the grid. *Resource and Energy Economics* 82, 101480. DOI 10.1016/j.reseneeco.2025.101480
(printed on the article). **Read: sections 4, 5, 6 in part, 8.** One community. Proposition 1: with
cost-reflective tariffs only welfare-improving communities are feasible. Lemma 7: with a retail margin above cost,
welfare-reducing communities form. That is our wedge (private saving delta against real saving c0) in another setting, with an
exogenous margin. They credit the tariff feedback to Abada et al.

## 3. Other works checked

| Work | Read | Relation |
|---|---|---|
| Eriksen, Kazempour (2026), arXiv:2609.39398 | full text | Netting game under two prices. Spreads exogenous, grand coalition only. Our "no spread, no gain" and netting-gain bounds are close to immediate from its structure: present them as simple lemmas. See `eriksen2026_netting.md` |
| Lee, Hildebrand, Büyüktahtakın (2026), arXiv:2609.11116 | full text | Integer programming games, stable partitions, certified to n = 16. No market, no externality. See `lee2026_cipg.md` |
| Basso, Basso, Rönnqvist, Weintraub (2021), *EJOR* 289(2), 569-581, 10.1016/j.ejor.2020.07.039 | **abstract only** | Coalitions form before Cournot competition, so they change prices and output of others. Price effect comes from product-market competition. Full text must be read |
| Öner, Kuyzu (2021), *Transp. Res. E* 154, 102447, 10.1016/j.tre.2021.102447 | **abstract only** | Branch-and-cut-and-price for a core-stable coalition of minimum system cost. Limits any algorithmic claim |
| Razghandi, Amoozad Mahdiraji, Mehregan, Garza-Reyes (2026), *Oper. Manag. Res.* 19(3), 51, 10.1007/s12063-026-00616-w | **abstract only** | Coalition structure for economic lot-sizing games, least core. So "coalition structure in lot-sizing" is taken |
| Park, Lai, Seshadri (2016), *Prod. Oper. Manag.* 25(7), 1245-1260, 10.1111/poms.12551 | **abstract only** | Two firms share inventory beside a commodity market; the value of sharing comes mainly from transaction costs. Transaction costs appear exogenous (to confirm) |
| Askeland, Backe, Bjarghov, Korpås (2020), *Energy Econ.* 94, 105065, 10.1016/j.eneco.2020.105065 | **abstract only** | **Read next.** Local trading feeds back on a cost-recovering grid tariff, and is compared with no local trading. Their finding is that total cost *falls*. Closest to our comparison with a ban; no coalition formation visible in the abstract |
| Vaishampayan, Kamgarpour (2026), *IEEE Trans. Smart Grid* 18(1), 830-843, 10.1109/tsg.2026.3727231 (arXiv:2603.05169) | most of arXiv v1 | Stable partition of a grid with externalities and tariffs that recover cost, by enumeration. No fixed cost spread over volume. In their case study the stable partition also has the lowest cost |
| Lo Prete, Hobbs (2016), *Applied Energy* 169, 524-541, 10.1016/j.apenergy.2016.01.099 | **not read** | Cited by Abada et al. for private and social objectives that differ when microgrids form. Must be read |
| Pagano (1989), *Q. J. Econ.* 104(2), 255-274, 10.2307/2937847 | **abstract only** | Trading volume and liquidity reinforce each other; fragmentation can lower welfare |
| Abada, Ehrenmann, Lambin (2020), *Energy J.* 41(1), 113-150, 10.5547/01956574.41.1.iaba | **abstract only** | Core of an energy community with lower network fees as a source of gain |

## 4. What we did not find elsewhere

Absence in this search is weak evidence. Each item needs the full texts marked above before it is claimed.
Askeland et al. and Lo Prete and Hobbs matter most for item 1.

1. **Harm against a ban, not against an optimum.** A comparison of all equilibria with and without alliances that does
   not depend on equilibrium selection. Conditional on the confirmatory runs.
2. **The exact condition** rho > c0 with the bound phi (Q0 - QA) / QA. The algebra is short. It is a clean statement, not a
   deep theorem.
3. **Existence and enclosure of all equilibria** when coalition values come from integer programmes. Abada et al. leave
   existence open because fixed-point theorems for continuous maps fail; monotonicity avoids that. The argument needs
   price-taking and one scalar price, and must be written out and checked.
4. **Production content**: setups, stochastic demand, two-sided trade (plants both buy and sell hours), and which plants ally
   when the spread moves.
5. **Computation** at N = 10 to 14 with a parametric price. It must be positioned against Öner and Kuyzu and Lee et al.

## 5. Consequences for the paper

- Cite Abada et al. in the first page and state the difference plainly.
- Drop "alliances drain the market" as the headline contribution. A defensible one is: *when does allowing capacity
  alliances cost the industry more than banning them, and how can this be decided without choosing an equilibrium?*
- Items 1 and 3 carry the weight. If the confirmatory runs fail, item 1 disappears and what remains is thin for ITOR.
- The policy benchmark (two-part tariff) must be credited to earlier work.

## 6. Limits of this check

- Searches: web search and an arXiv-centred index, English only. Terms covered bypass and average-cost pricing, energy communities and grid
  tariffs, internalisation of order flow, liquidity externalities, private and public B2B exchanges, inventory sharing beside spot markets,
  freight platforms, balancing groups, and partition-function games.
- Searches on inefficient bypass (telecom, gas, post) and on internalisation found surveys, not the original theory papers. That literature
  is old and large, and a model with coalitions may exist there. TODO.
- Forward citations of Abada et al. (2020): 65 counted by OpenAlex. We screened the titles of the records returned and opened three
  abstracts (Askeland et al., Vaishampayan and Kamgarpour, and Abada et al. 2025 on risk sharing). No title pointed to the same question outside energy.
  Google Scholar was not searched.
