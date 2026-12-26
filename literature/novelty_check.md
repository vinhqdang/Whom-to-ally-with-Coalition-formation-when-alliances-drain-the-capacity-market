# Novelty check: alliances that raise total cost by draining a market

Date of search: 2026-12-26. This is a targeted check, not a systematic review.

**Claim tested.** Coalitions that pay for their members can raise the total cost of all firms, because netting inside a
coalition removes volume over which an intermediary spreads a fixed cost, so the spread rises for everybody.

## 1. Answer

**The mechanism is not new.** Abada, Ehrenmann and Lambin (2020) already combine a coalition game, an optimal partition
restricted to stable coalitions, and a tariff that must recover a fixed cost, solved as an equilibrium between
the partition and the tariff. They also show that the equilibrium falls short of the welfare optimum. Kranton
(1996) has the general form: bilateral exchange thins the market, which makes bilateral exchange more attractive, and an
inefficient outcome can persist. Lo Prete and Hobbs (2016) go further: they compare a coalition with *no* coalition under
average-cost pricing and give a case that pays its members and lowers total welfare, next to cases that raise it.

The paper cannot be sold as "first to show that profitable coalitions hurt the system through a cost-recovery price".
What we did not find elsewhere is narrower and is listed in section 4.

## 2. Closest works

### Abada, Ehrenmann, Lambin (2020) - highest overlap
Unintended consequences: The snowball effect of energy communities. *Energy Policy* 143, 111597.
DOI 10.1016/j.enpol.2020.111597. **Read: full text of the published version, and most of the 2018 working paper.**

| Element | Theirs | Ours |
|---|---|---|
| Members | households in one building (2 buildings of 6) | any plants, up to 4 per alliance (N = 10, 14) |
| Value of a coalition | linear programme: solar, battery, shared connection | stochastic lot-sizing with setups (integer) |
| Cost of cooperating | proportional to number of pairs | same form |
| Partition | best partition into stable coalitions (nonempty core) | cost-minimising partition; LP-IP gap measures instability |
| Fixed cost | grid cost, exact recovery by one of three tariff parts | c0 per hour plus phi, recovered by the spread, capped |
| Price taking | coalitions do not anticipate the tariff | same |
| Equilibrium | Definition 6: partition optimal at tariff, tariff recovers cost | same structure |
| Existence, uniqueness | left open for future research (section 6, appendix F.3): "standard fixed point theorems" cannot be used because partitioning is integer | existence follows from monotonicity (Tarski); all equilibria enclosed |
| Computation | enumerate all partitions, iterate | specialised branch and bound, lazy set partitioning, reuse over spreads |
| Welfare | compared with a planner's optimum; "prisoner's dilemma" | compared with *banning* alliances, and with a two-part tariff |

Table 3, handshake cost 50: welfare with coordination cost is 98 to 242 euros per year; without that cost it is 342 to 826.
At handshake cost 10 the ranges are 397 to 581 and 517 to 881. All are below the planner's optimum. **Welfare without communities is not reported**, so
the paper does not say whether communities are worse than none. Best tariff: the per-connection fee when
coordination is cheap, the energy tariff when it is expensive (section 5.3). They also report a second equilibrium at a very high
starting tariff (footnote in section 5). They state that results come from numerical examples, not proofs.

### Lo Prete, Hobbs (2016) - takes the comparison with "no coalition"
A cooperative game theoretic analysis of incentives for microgrids in regulated electricity markets. *Applied Energy* 169,
524-541. DOI 10.1016/j.apenergy.2016.01.099. **Read: full text.**
Three players: a regulated utility, an investor, and the customers at one node. The regulated price is revenue requirement over sales, so
it is an average-cost price found by a fixed-point iteration (appendix C; convergence not guaranteed). All results are
gains relative to *no microgrid*. Figure 2 is a two-by-two map of private value against social value:
- Scenarios I, II, IV: both positive.
- Scenario III: private value negative, social value positive.
- **Scenario V** (fixed costs seven times higher, microgrid capital cost tripled): private value +18,207, other customers
  -18,840, **social value -633** (thousand dollars over four years).
Their explanation is ours: when the price exceeds marginal cost, lost sales raise the price for the others. They propose marginal-cost
or two-part pricing. Difference: one possible microgrid, five hand-picked scenarios, no endogenous partition of many firms, no
analysis of several equilibria, no general condition. So "private gain, social loss, against a ban" and a "good or bad" map **exist as a concept**.

### Askeland, Backe, Bjarghov, Korpås (2021)
Helping end-users help each other: Coordinating development and operation of distributed resources through local power markets and
grid tariffs. *Energy Economics* 94, 105065. DOI 10.1016/j.eneco.2020.105065. **Read: full text except the detail of appendix B.**
Local market allowed (LM) against not allowed (NOLM), each at a cost-recovering tariff. Cost is 1.2% above the optimum with the
market and 4.1% without, and LM Pareto-dominates. They note that at fixed tariffs LM can never cost more, and that the tariff response can
hurt some agents. Grid cost is an investment that falls with use and sunk cost is left out, so the cost
shift behind our harm is absent. They find **two equilibria**, the second being full disconnection, and state that this is not general. No coalition formation. So the
"allowed against banned" design also exists, for one case and without covering all equilibria in the comparison.

### Basso, Basso, Rönnqvist, Weintraub (2021)
Coalition formation in collaborative production and transportation with competing firms. *EJOR* 289(2), 569-581. DOI
10.1016/j.ejor.2020.07.039. **Read: full text.**
Partition function game: Cournot competition after coalitions form. They compare with the partition without collaboration (P0): in the
example most partitions raise profit and lower social welfare. Stability means no split pays, or members do better than alone. Seven
firms by enumeration; exact runs up to 9, heuristic up to 11. The externality is market power in the output market, not a shared fixed cost, and production has no setups.
It is the closest OR paper in style and shows that "profitable coalitions, lower welfare" is known in OR too.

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
| Öner, Kuyzu (2021), *Transp. Res. E* 154, 102447, 10.1016/j.tre.2021.102447 | **abstract only** | Branch-and-cut-and-price for a core-stable coalition of minimum system cost. Limits any algorithmic claim |
| Razghandi, Amoozad Mahdiraji, Mehregan, Garza-Reyes (2026), *Oper. Manag. Res.* 19(3), 51, 10.1007/s12063-026-00616-w | **abstract only** | Coalition structure for economic lot-sizing games, least core. So "coalition structure in lot-sizing" is taken |
| Park, Lai, Seshadri (2016), *Prod. Oper. Manag.* 25(7), 1245-1260, 10.1111/poms.12551 | **abstract only** | Two firms share inventory beside a commodity market; the value of sharing comes mainly from transaction costs. Transaction costs appear exogenous (to confirm) |
| Vaishampayan, Kamgarpour (2026), *IEEE Trans. Smart Grid* 18(1), 830-843, 10.1109/tsg.2026.3727231 (arXiv:2603.05169) | most of arXiv v1 | Stable partition of a grid with externalities and tariffs that recover cost, by enumeration. No fixed cost spread over volume. In their case study the stable partition also has the lowest cost |
| Pagano (1989), *Q. J. Econ.* 104(2), 255-274, 10.2307/2937847 | **abstract only** | Trading volume and liquidity reinforce each other; fragmentation can lower welfare |
| Abada, Ehrenmann, Lambin (2020), *Energy J.* 41(1), 113-150, 10.5547/01956574.41.1.iaba | **abstract only** | Core of an energy community with lower network fees as a source of gain |

## 4. What we did not find elsewhere

Absence in this search is weak evidence. Razghandi et al. and Öner and Kuyzu are still read only as abstracts.

1. **A guaranteed comparison over all equilibria.** The comparison "allowed against banned" is known (Lo Prete and Hobbs;
   Askeland et al.; Basso et al.). What we did not find is a verdict that holds for every pair of equilibria. Protocol v2 did not
   confirm a robust harmful region at N = 10 (`results/harm_report.md`), so this is a method, not a strong finding.
2. **Existence with integer partitions.** Abada et al. leave this open. In our model volume is nonincreasing in the spread, so the
   spread map is nondecreasing and Tarski's theorem applies. Three caveats: the spread is capped, and at the cap the fixed cost may
   not be recovered; partitions are cost-minimising and not required to have a nonempty core, unlike in Abada et al.; the
   technique is standard. It must be written out and checked.
3. **A general condition** (rho > c0) and a bound on the harm. Lo Prete and Hobbs give the intuition, price above marginal
   cost, but no condition for many firms. The algebra is short.
4. **Production content**: setups, stochastic demand, plants that both buy and sell hours.
5. **Computation** at N = 10 to 14 with a parametric price; Basso et al. stop at 9 exactly, on a different game. To be positioned against
   Öner and Kuyzu and Lee et al.

## 5. Consequences for the paper

- Not claimable: the mechanism, harm against a ban, the "good or bad" map as an idea, two equilibria, and the two-part tariff remedy.
- A paper that only maps where alliances help or hurt would read as Lo Prete and Hobbs plus Abada et al. moved to lot-sizing.
- What could carry a paper is theory: existence and enclosure of all equilibria, plus a **tight worst-case bound** on how much
  allowing alliances can cost compared with banning them. The second part is not proven and was not searched for yet.

## 6. Limits of this check

- After reading the four papers above, one short search for existence results on cost-recovery tariffs with coalitions or discrete adoption
  found nothing relevant. Average-cost pricing and contestable markets were not searched. TODO.
- Razghandi et al. (2026) could not be downloaded: the publisher's site was down.
- Searches: web search and an arXiv-centred index, English only. Terms covered bypass and average-cost pricing, energy communities and grid
  tariffs, internalisation of order flow, liquidity externalities, private and public B2B exchanges, inventory sharing beside spot markets,
  freight platforms, balancing groups, and partition-function games.
- Searches on inefficient bypass (telecom, gas, post) and on internalisation found surveys, not the original theory papers. That literature
  is old and large, and a model with coalitions may exist there. TODO.
- Forward citations of Abada et al. (2020): 65 counted by OpenAlex. We screened the titles of the records returned and opened three
  abstracts (Askeland et al., Vaishampayan and Kamgarpour, and Abada et al. 2025 on risk sharing). No title pointed to the same question outside energy.
  Google Scholar was not searched.
