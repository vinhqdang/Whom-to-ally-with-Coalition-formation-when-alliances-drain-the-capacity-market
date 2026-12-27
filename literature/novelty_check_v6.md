# Novelty check v6: a few large firms choose whom to ally with, knowing that their choice moves the market

Date of search: 2026-12-27. Targeted check, not a systematic review.

**Claim tested.** A finite number of firms with stochastic lot-sizing problems either ally (share machine hours inside a group) or trade
hours on a market whose spread rises when volume leaves it. Each firm chooses its partners in its own interest and
anticipates that joining or leaving changes the spread, and that others respond.

## 1. Answer

No work found has this combination, but **each ingredient is known**. The economic principle cannot be claimed. What is left is a
coalition-structure result for finitely many anticipating firms, and its production content. That is narrow: it needs a theorem.

## 2. What is taken

| Idea | Source | Read |
|---|---|---|
| Exchange outside the market thins it, which makes such exchange self-sustaining | Kranton (1996), *Am. Econ. Rev.* 86(4), 830-851 (DOI: TODO) | in part, see `novelty_check.md` |
| The same for vertical integration: it thins the input market, with strategic complementarity and several equilibria | McLaren (2000), *Am. Econ. Rev.* 90(5), 1239-1254, 10.1257/aer.90.5.1239 | abstract |
| N firms, some integrated, the rest in the market; integration weakens the outside option of the others | McLaren (1999), *J. Int. Econ.* 48(1), 121-138, 10.1016/s0022-1996(98)00037-3 | abstract, model overview of the working paper |
| Benefits of long-term relationships that are "self-enforcing" because spot markets have scale efficiencies; measured in US trucking | Harris and Nguyen, "Long-Term Relationships and the Spot Market: Evidence from US Trucking", version of 13 May 2025 (no DOI verified) | introduction, keyword search of the rest |
| Large participants match internally instead of on the common platform, which is inefficient | Agarwal, Ashlagi, Azevedo, Featherstone, Karaduman (2019), *Am. Econ. Rev.* 109(11), 4026-4070, 10.1257/aer.20180771 | abstract |
| Finitely many traders with price impact choose trading groups; the grand coalition is the only strongly stable structure | Bloch and Ghosal (1997), *J. Econ. Theory* 74(2), 368-384, 10.1006/jeth.1996.2266 | full text |
| Alliance values from an operational integer programme inside a partition function game; ignoring how outsiders respond gives false stability; capacity changes who allies | Kwon, Stauffer, Klibi, Montreuil (2026), preprint of 8 June 2026, 10.2139/ssrn.6923014 | all but the appendices and the end of section 5 onwards |
| Finitely many firms, coalitions with externalities, Cournot market afterwards, enumeration | Basso, Basso, Ronnqvist, Weintraub (2021), *EJOR* 289(2), 569-581, 10.1016/j.ejor.2020.07.039 | full text |
| Alliances among three competing retailers on supply exchanges | Granot and Sosic (2005), *Manage. Sci.* 51(1), 92-105, 10.1287/mnsc.1040.0213 | abstract |
| Groups of power producers with market power against pooling of uncertainty | Zhang, Johari, Rajagopal (2015), *IEEE Trans. Power Syst.* 30(3), 1624-1632, 10.1109/tpwrs.2014.2385869 | abstract; the text has no notion of leaving a group (keyword search) |
| Coalition structure for economic lot-sizing, no externality mentioned | Razghandi, Amoozad Mahdiraji, Mehregan, Garza-Reyes (2026), *Oper. Manag. Res.* 19(3), 51, 10.1007/s12063-026-00616-w | **abstract only** |
| Alliance formation in the target journal | Peng, Cai, Xu, Yang, Zhang (2026), *Int. Trans. Oper. Res.*, 10.1111/itor.70190 | abstract |

## 3. The closest gap

**Bloch and Ghosal (1997), after reading.** Two types of identical traders, one good each, no transferable utility. Each trader belongs to exactly one trading group and cannot
trade outside it, so the utility U(k, l) of a group does not depend on the other groups: there is no externality between groups. The grand coalition wins because utility
grows with the size of a symmetric market. Their proof does not transfer: our alliances keep trading on one common market and are heterogeneous. The warning does transfer: if pooling costs
nothing, one alliance of everybody pays no spread and is the cheapest structure. In our model partner choice has content only because cooperation has a cost (kappa per pair) or a size limit.
That cost must be justified, not assumed for convenience.

**Kwon et al. (2026), after reading.** This narrows the gap. They state the question we wanted ("which alliances are implementable under rational outsider responses"), use integer programmes for the
values, and show that a characteristic function certifies stability that does not exist and overstates a payoff by up to 165%. Differences: their externality is customer access, not a
market for capacity; there is no market to return to, no inventory, no lot-sizing; three or four firms, all partitions enumerated;
no general theorem about stability. Consequence: **"ignoring the response of others gives wrong partners" cannot be our main message** (item 2 below). They cite Basso et al. as closest.

Abada, Ehrenmann and Lambin (2020), 10.1016/j.enpol.2020.111597, have the same loop (coalitions, volume, cost-recovering tariff) and exclude
anticipation by assumption: members "cannot anticipate the reaction of the DSO or the one of the other households" (2018 working
paper, section 3.1). Our own protocols v1 and v2 also assumed price taking. With a few large firms that assumption fails.

Not found elsewhere:
1. In the same model, two opposite effects on stability: draining makes the market a worse outside option, but a leaver brings its
   volume back and repairs the market. Which one wins, and for which group size or firm size?
2. How far partner choice and stability are wrong when firms are treated as price takers.
3. The effect of setups and stock on both. Setups make volume lumpy, so one firm can move the spread a lot.
4. A method that finds stable structures when the value of a group depends on the whole partition through one number, the spread.

Item 4 is the most promising algorithmic point: the externality passes through a single scalar, unlike a general partition function game.
This is an idea, not a result.

## 4. Exploratory numbers (test data, not evidence for a claim)

Six firms, four instances (base configuration of protocol v1, seeds 0 to 3, first six plants), groups of at most four, equal sharing for partner choice, r = 0.1.
Of the single alliances, 58% hold if the market were intact, 94% if the leaver takes the drained spread as given, 85% if the spread reacts (k = 0.2);
17%, 48%, 24% for k = 0.4. The best partners change for 29% to 46% of firms (k = 0.05, 0.2, 0.4). The median loss from
ignoring the effect is close to zero. At r = 0.2 and above the market is already at the spread cap and nothing changes.

**Role of setups** (same instances, same absolute kappa and phi, r = 0.1). Share of single alliances that hold if the leaver faces an intact market / a drained market
at a fixed spread / a drained market that reacts:

| | k = 0.2 | k = 0.4 |
|---|---|---|
| no setup (f = 0, setup hours 0, capacity reduced by them) | 4% / 27% / 7% | 0% / 1% / 0% |
| setups as in the base case | 58% / 94% / 85% | 17% / 48% / 24% |
| setup cost times 4 | 65% / 97% / 84% | 20% / 40% / 23% |

With setups the plants want to trade about five times more hours (3517 against 747 at the lowest spread, six plants), so there is much more to gain from an alliance. Beyond the base level more setup cost changes
little. So the presence of setups matters a lot here; "more setups, stronger alliances" is not supported. Part of the effect is simply the larger volume at the same kappa.
If kappa and phi are scaled to each case instead, alliances without setups are still rare (0% to 7% with reaction at k = 0.2).

## 5. Risks

- A referee may say: Kranton or McLaren plus Basso et al., moved to lot-sizing. Items 1 and 3 must be theorems to answer this.
- Without a cost of cooperation the grand coalition is best and the question is trivial (see section 3).
- Kwon et al. are active on alliance formation with externalities; the journal version may go further.
- The spread rule (average cost, one intermediary) is a modelling choice. With a few firms, prices may be bargained instead.
- The effect exists only in a middle range of market cost.

## 6. Limits

- Read only as abstracts: most rows above. Full text needed for McLaren (2000), Razghandi et al. (download returned a web page), Granot and Sosic.
- Not read, no abstract found: Debia (2021), "Facilitating power markets integration: A cooperative game with externalities approach", 10.2139/ssrn.3913774. The title is close.
- Forward citations were screened by keyword (OpenAlex, first eight hits per term) for Kranton, McLaren (2000), Bloch and Ghosal, Granot and Sosic, Basso et al., and Abada et al. English only. Google Scholar not searched.
- Airline alliances and interbank netting: one query each, nothing useful returned. TODO.
