# Scan of top journals, 2018-2026

OpenAlex title search over 18 journals (Management Science, Operations Research, M&SOM, POM, EJOR, MOR, GEB, Mathematical Programming, ITOR, TR-B, TR-E, IJPE, JET, Econometrica, ...), 19 title terms (two others failed: "cooperation", "partner"):
517 papers, 128 on coalitions, alliances, stability or cost allocation. Only titles and some abstracts were read, except where stated.

What the field does: (a) proves the core nonempty for one more operational problem; (b) computes core or nucleolus by row generation; (c) two- or three-firm models of alliance choice; (d) few papers choose the groups and enforce stability together.

Paper to improve on (main text and parts of the e-companion read): Hyunwoo Lee, Robert Hildebrand, I. Esra Buyuktahtakin, "Cooperative Integer Programming Games: Core Stability and Optimal Coalition Structures", arXiv:2609.11116 (preprint, September 2026).
Own statement of limits: optimality certified only up to 16 players; closing larger gaps "calls for decomposition or branch-and-price"; protection against merging is open; one instance per setting.

Close work:
- Mario Guajardo, Mikael Ronnqvist, "Operations research models for coalition structure in collaborative logistics", EJOR 240(1), 2015, 147-159 (abstract).
- Nihat Oner, Gultekin Kuyzu, "Core stable coalition selection in collaborative truckload transportation procurement", TR-E 154, 2021, 102447, 10.1016/j.tre.2021.102447 (abstract): one stable coalition, row and column generation inside branch and bound.
- "Finding core for coalition structure utilizing dual solution", Artificial Intelligence, 2015 (abstract; authors and DOI TODO): uses the dual to test the core of a coalition structure. Must be read in full: closest to our dual certificate.
- "A column generation approach to the coalition formation problem in multi-agent systems", Computers & Operations Research, 2003 (abstract; authors TODO): column generation without stability.

Not found so far: the statement that the set-partitioning relaxation never uses a coalition with an empty core, and its use to drop stability constraints from pricing. The proof is three lines, so it may be known as folklore.
