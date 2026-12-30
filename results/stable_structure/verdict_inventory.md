# Which firms should share a warehouse so that no group breaks up?

Group cost = site cost + transport + safety stock (square root of pooled variance) + coordination cost per pair of members. Code: `inventory.py`, `exact.py`; numbers: `paper_assets.txt`, `inventory_summary.txt`.

**Exact, 14 firms (360 games).** The price of stability exceeds 1 in 36 games; largest 1.065. In 20 of them all 14 firms together are cheapest and cannot be held together.

**Procedure against exact.** Cheapest partition optimal in 360 of 360 games, cheapest stable partition in 359, largest error 0.13%.
An earlier version of the search was weaker: it was up to 6.1% above the cheapest stable partition on these games, and in two games with 20 firms its "cheapest" partition cost more than its stable one. Its stored runs were replaced.

**Larger games.** 20 firms, 360 games: unstable cheapest partition found in 17, premium at most 1.11%, gap at most 2.08%. 10 to 100 firms, 414 games: gap at most 0.83%; 100 firms: median 33 s, largest 254 s.

**Limits.** Synthetic data, independent demands, 18 games at each of 40, 60 and 100 firms. Above 14 firms partitions are the best found, with a proved lower bound.
Pricing adapts Shen, Coullard and Daskin (2003) and Shu, Teo and Shen (2005). For the lemma behind it see `literature/novelty_check_v15.md`.
