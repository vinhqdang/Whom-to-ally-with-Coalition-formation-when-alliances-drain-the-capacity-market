# Novelty check: best stable partition through the set-partitioning LP

Not settled. Closest works and what was read:
- Atsushi Iwasaki, Suguru Ueda, Naoyuki Hashimoto, Makoto Yokoo, "Finding core for coalition structure utilizing dual solution", Artificial Intelligence, 2015, 10.1016/j.artint.2015.01.001. **Full text not obtained** (publisher refuses automated access; conference version 10.1109/wi-iat.2013.99 also not readable). Search summaries say it uses the dual of coalition structure generation to test the core. Decisive for the general theorem.
- Zuo-Jun Max Shen, Collette Coullard, Mark S. Daskin, "A Joint Location-Inventory Model", Transportation Science 37(1), 2003, 40-55, 10.1287/trsc.37.1.40.12823. Author copy, searched by keyword and relevant passages read. Same cost structure as ours without coordination cost: set covering, column generation, pricing by sorting in O(n^2 log n), LP bound tight in all their instances. No game, no stability. **Column generation and pricing by sorting are theirs.**
- Flip Klijn, Marco Slikker, "Distribution center consolidation games", Operations Research Letters, 2005, 10.1016/j.orl.2004.06.005. Working paper, main results read. Core nonempty for identical independent demand; grand coalition only.
- Onder Tombus, Taner Bilgic, "A column generation approach to the coalition formation problem in multi-agent systems", Computers & Operations Research 31, 1635-1653, 10.1016/S0305-0548(03)00112-6 (abstract). No stability.
- Hyunwoo Lee, Robert Hildebrand, I. Esra Buyuktahtakin, arXiv:2609.11116. Stability by cuts; no LP argument of this kind.

Possible claims, if the 2015 paper does not contain them: (1) an optimal LP solution uses only groups with a nonempty core, so stability drops out of pricing; (2) for location-inventory pooling, the cost of stability is at most the LP gap, and it can be measured for 100 firms.
Not claimable: core of a partition = LP tight; dual prices as core payoffs; LP gap = least subsidy; column generation; pricing by sorting.
