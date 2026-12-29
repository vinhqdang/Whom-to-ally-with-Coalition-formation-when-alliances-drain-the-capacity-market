# Which firms should share a warehouse so that no group breaks up?

Group cost = site cost + transport + safety stock (square root of pooled variance) + coordination cost per pair of members. Code: `inventory.py`, `inventory_run.py`; numbers: `inventory_summary.txt`.

**Checks.** 480 pricing problems and 24 games (6 to 8 firms) against exhaustive search: 0 mismatches.

**Runs.** 414 random games, 10 to 100 firms, coordination cost 0.5, 2 or 8 per pair, site cost 0 or 100; one core.
- 100 firms: median 31 s, largest 114 s; distance to the lower bound median 0.04%, largest 0.76% (18 games).
- In 19 of 414 games the cheapest partition found contains a group with an empty core. Replacing it costs at most 1.36%.
- Median saving against staying alone: 45% to 57%, by size. These levels follow from the chosen cost parameters.

**Limits.** Synthetic data, one transport cost level, independent demands. "Cheapest" and "cheapest stable" are the best found among generated groups, with a proved lower bound, not proved optimal in every game. In 1 game of 100 firms the LP stopped on time; its bound is still valid.
Only 18 games at each of 40, 60 and 100 firms.
Without the coordination cost the cost model, column generation and pricing by sorting are those of Shen, Coullard and Daskin (2003). The general theorem is not in the 2015 paper of Iwasaki et al. (read in full), but it is a short step from known facts: see `literature/novelty_check_v15.md`.
