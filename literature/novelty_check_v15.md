# Novelty check: best stable partition through the set-partitioning LP

The 2015 paper does not contain the theorem. It may still be regarded as an easy consequence of known facts (see the end). Closest works and what was read:
- Atsushi Iwasaki, Suguru Ueda, Naoyuki Hashimoto, Makoto Yokoo, "Finding core for coalition structure utilizing dual solution", Artificial Intelligence 222, 2015, 49-66, 10.1016/j.artint.2015.01.001. **Full text read.**
  - Contains: the core of the best partition is nonempty exactly when the set-packing LP has an integer optimum (Section 3.2, Theorem 1); the dual solution is then a core payoff; the LP gap is the cost of stability (Section 6.3).
  - Does not contain: that an optimal LP solution uses only groups with a nonempty core; the best partition under stability inside each group; pricing or column generation (all allowed coalitions are listed: 1,000 to 10,000 random ones, 1,000 agents); logistics or inventory.
  - Section 6.2: without transfers between groups "the idea of CoreD is no longer applied", and they expect to need "an entirely different technique from the dual solution". Their problem there still lets mixed groups block, up to epsilon. Ours only lets subsets of a group block, so we do not solve their open case.
- Zuo-Jun Max Shen, Collette Coullard, Mark S. Daskin, "A Joint Location-Inventory Model", Transportation Science 37(1), 2003, 40-55, 10.1287/trsc.37.1.40.12823. Author copy, searched by keyword and relevant passages read. Same cost structure as ours without coordination cost: set covering, column generation, pricing by sorting in O(n^2 log n), LP bound tight in all their instances. No game, no stability. **Column generation and pricing by sorting are theirs.**
- Flip Klijn, Marco Slikker, "Distribution center consolidation games", Operations Research Letters, 2005, 10.1016/j.orl.2004.06.005. Working paper, main results read. Core nonempty for identical independent demand; grand coalition only.
- Onder Tombus, Taner Bilgic, "A column generation approach to the coalition formation problem in multi-agent systems", Computers & Operations Research 31, 1635-1653, 10.1016/S0305-0548(03)00112-6 (abstract). No stability.
- Hyunwoo Lee, Robert Hildebrand, I. Esra Buyuktahtakin, arXiv:2609.11116. Stability by cuts; no LP argument of this kind.

Possible claims: (1) an optimal LP solution uses only groups with a nonempty core, so stability drops out of pricing; (2) for location-inventory pooling, the cost of stability is at most the LP gap, and it can be measured for 100 firms.
Not claimable: core of a partition = LP tight; dual prices as core payoffs; LP gap = least subsidy; column generation; pricing by sorting.

Weakness of claim (1): it says that groups in the LP support satisfy V(S) = value of the best balanced split of S. That is a short step from Bondareva-Shapley and from the totally balanced cover (Shapley and Shubik, "On market games", 1969, from memory, to be verified). It should be presented as a lemma with a useful consequence, not as the main result.
The main result has to come from the warehouse-sharing problem itself: a proved bound on the cost of stability, or conditions under which it is zero.

## Bounds on the price of stability (`theory/price_of_stability.tex`)

- arXiv:2609.11116, Section 4.3, on their heuristic: "we claim no approximation ratio, and none is available without further assumptions on V". We give one for nondecreasing costs (harmonic number) and constants for warehouse sharing.
- Martin Hoefer, "Strategic Cooperation in Cost Sharing Games", arXiv:1003.3131 (relevant pages read): core and strong equilibria of the whole player set; the strong price of anarchy is 1. No partition into separately stable groups.
- Harmonic bounds on the price of stability are classical for Nash equilibria of network design games (Anshelevich, Dasgupta, Kleinberg, Tardos, Wexler, Roughgarden, SIAM J. Comput. 38(4), 2008, 1602-1623). Different game, different stability notion.
- The greedy step (group of least average cost, equal split) is the greedy set-cover argument, and groups of least average cost are an old idea in coalition formation. The harmonic bound should be presented as an easy theorem.
- Three web searches found no bound for partitions whose groups each have a nonempty core. This is not proof of novelty. Still to check: Farrell and Scotchmer, "Partnerships", QJE 1988 (from memory); work on clubs and optimal group size, where the identical-firm case may be known.
