# Novelty check: a mechanism under which plants want to stay

Date of search: 2026-12-27. A targeted check, not a systematic review.

**Idea tested.** Plants trade machine hours through rules (for example a descending-price auction). Each plant knows its own need privately. The rules should
make truth-telling best (IC), staying better than leaving (IR), need no subsidy (BB), and keep most of the savings (efficiency). Money is allowed.
Setups make the value of hours lumpy, stock links the periods.

## 1. Answer

**An auction for machine hours is not new by itself, and neither is "nobody wants to leave in any period".** Three simple versions of the idea are taken:

1. *Auction for production capacity, or VCG for lot-sizing costs*: taken (Lok; Sun et al.; Kang et al.; Chen et al.).
2. *Truthful, voluntary, self-financed trade over many periods*: solved in general (Bergemann and Välimäki; Athey and Segal; Skrzypacz and Toikka).
3. *Simple prices when fixed costs make values lumpy, with a loss that stays bounded as the market grows*: taken (Milgrom and Watt).

**Correction of an earlier statement.** The impossibility theorem of Myerson and Satterthwaite is for one-shot trade. With repeated trade all four properties can hold together. Skrzypacz and Toikka give
the exact condition.

**What we did not find**: the use of that condition to decide **who should ally with whom**, and its form when a leaver keeps its own stock.

## 2. Closest works

| Work | Read | What it takes away | What it leaves |
|---|---|---|---|
| Skrzypacz, Toikka, "Mechanisms for Repeated Trade", *AEJ: Microeconomics* 7(4), 252-293, 10.1257/mic.20140173 | introduction, start of the model, last section with Proposition 1' | **necessary and sufficient condition** for efficient, voluntary, unsubsidised trade over time, for n agents: sum over i of the worst-case expected surplus given i's first private information >= (n-1) times expected surplus | group is given; outside option normalised to zero (footnote 3 sets the question aside); no production |
| Bergemann, Välimäki, "The Dynamic Pivot Mechanism", *Econometrica* 78(2), 771-789, 10.3982/ECTA7260 | **abstract only** | truth-telling and staying are best after every history | budget: see Yoon |
| Athey, Segal, "An Efficient Dynamic Mechanism", *Econometrica* (2013), 10.3982/ECTA6995 | as described by Skrzypacz and Toikka | balanced budget in every period | as above |
| Yoon, "On budget balance of the dynamic pivot mechanism", *Games Econ. Behav.* (2015), 10.1016/j.geb.2015.07.001 | downloaded, not read | budget of the pivot mechanism with participation fees | TODO |
| Yenmez, "Self-Financing Efficient Trade in Networks", arXiv:2612.36011 (21 Dec 2026) | introduction, start of section 2, part of the supplement on production | **which network structures can pay for themselves** under dominant strategies, ex post participation and a budget that holds at every profile; the supplement treats production | static; each trader trades at most once; network given, not chosen; outside payoffs zero unless stated; no stock. **Closest to the candidate gap, and very recent** |
| Lok, "Auction mechanisms in supply chain optimization", PhD thesis, Maastricht 2007, 10.26481/dis.20070628rl | section 2.1-2.2, start of 5.5, summary | **auctions with lot-sizing costs over several periods**; VCG gives the least-cost plan; setups make supply a complement; VCG between one supplier and one buyer can need a subsidy as large as the whole saving; with setups VCG need not match any price equilibrium | one buyer, several suppliers; deterministic; no staying decision; no choice of group |
| Milgrom, Watt, "A Walrasian Mechanism with Markups for Nonconvex Markets", 2025 manuscript (published version TODO) | abstract, start of introduction, extracts | fixed costs, no deficit, envy-free, truthful in the limit, loss bounded | large markets; no time, no stock, no groups |
| Sun, Li, Fan, Zhang, Zhao, Huang, "A double-sided bundle auction mechanism for collaborative additive manufacturing", *J. Manuf. Syst.* 85, 473-486, 10.1016/j.jmsy.2026.02.006 | **abstract only** | two-sided bundle auction between manufacturers; claims IC, IR, BB and efficiency | one period as far as the abstract shows; no setups or stock mentioned |
| Kang, Xu, Zhong, Tan, Huang, "Double Auction-Based Manufacturing Cloud Service Allocation in an Industrial Park", *IEEE T-ASE*, 10.1109/tase.2020.3029081 | **abstract only** | multi-unit double auctions for shared manufacturing capacity | as above |
| Chu, "Truthful Bundle/Multiunit Double Auctions", *Manage. Sci.* 55(7), 1184-1198, 10.1287/mnsc.1090.1015 | **abstract only** | truthful, balanced, efficient in the limit, with bundles | one period, large markets |
| Loertscher, Mezzetti, "A dominant strategy double clock auction with estimation-based tâtonnement", *Theor. Econ.* 16(3), 943-978, 10.3982/te3311 | **abstract only** | two-sided clock auction, no deficit | homogeneous good, one period |
| Guo, Zhang, Cheng, *IJPE* 278, 109430, 10.1016/j.ijpe.2024.109430; *Transp. Res. E* 195, 103964, 10.1016/j.tre.2025.103964 | **search summaries only** | changing marginal costs; online bundle version with changing demand | setups and stock: TODO |
| Chen, Roundy, Zhang, Janakiraman, "Efficient Auction Mechanisms for Supply Chain Procurement", *Manage. Sci.* 51(3), 467-482, 10.1287/mnsc.1040.0329 | **abstract only** | Vickrey auctions with production and transport costs | one buyer |
| Xu, Huang, Cheng, "Truthful, Budget-Balanced Bundle Double Auctions for Carrier Collaboration", *Transp. Sci.* 51(4), 1365-1386, 10.1287/trsc.2016.0694 | **abstract only** | the same programme in carrier collaboration | no production |

## 3. Candidate gap: which alliances can run on self-interest alone?

For a group A let G_A be its total saving against everybody working alone. If outside options are worth zero in the sense above, the condition of Skrzypacz and Toikka can be rewritten as

    sum over i in A of ( E[G_A] - worst case over i's private information at signing of E[G_A | that information] )  <=  E[G_A].

In words: *the total effect of what members already know at signing must not exceed the expected saving*. If it holds, one signing fee per member and suitable transfers make truth and staying each member's own best choice. If it fails, no
self-financed rule can reach the full saving with that group.

This turns "whom to ally with" into an optimisation problem: **split the plants into groups that satisfy the condition, with the largest total saving**.

What would have to be ours:

1. **Leaver with stock.** The value of leaving depends on the leaver's own stock and so on the production plan. The published condition does not cover this as stated. Its extension is the first theorem to try. Not proven.
2. **Setups.** Yenmez (2026, Corollary S.2) already shows, for one producer with known costs, at least as many buyers as units and a budget that must hold at every profile, that efficient production pays for itself if and only if average cost does not fall with output. A setup makes average cost fall, so it can only fail there. Do setups make fewer or more groups satisfy the condition? Not known to us; they raise savings and the effect of private information.
3. **Group size.** Adding a member raises the saving but adds one term on the left. Whether there is a best size is open.
4. **Algorithm.** Choice of groups with this condition in the pricing problem, using the exact value function already coded.

Main risk: a referee may call items 2 to 4 an application of Proposition 1'. Item 1, or a structural result for item 2, is needed for a paper.

## 4. Suggested go/no-go test (not run)

Small instances with exact computation: for groups of 2 to 4 plants, compute both sides of the condition with and without setups. NO-GO if nearly all groups satisfy it or nearly none does, or if the groups chosen with the condition are nearly always
those chosen by saving alone. Thresholds to be fixed before running.

## 5. Limits of this check

- English only; OpenAlex, web search, an arXiv-centred index. Many rows rest on abstracts.
- A follow-up search found Yenmez (2026), which asks a neighbouring question for given networks. It covers no choice of groups in the parts read.
- Two searches on groups that run a mechanism (membership fees, private information, partner choice in operations) gave no direct match. Adjacent and unread: collusion-proof dynamic mechanisms; Gansterer and co-authors on the cost of incentive compatibility in carrier collaboration.
- Not searched: electricity (energy communities), cartel theory with private costs, takaful and mutual insurance with private risk. The same condition may have been used there to select groups.
