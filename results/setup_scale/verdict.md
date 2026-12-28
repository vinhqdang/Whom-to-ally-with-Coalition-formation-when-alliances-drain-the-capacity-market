# Setup-cost scale: what the runs say

**First sweep (rule in `plan.md`).** The rule formally gives "supported" in both settings (`verdict.txt`), but it is weak evidence: 3 and 5 pairs, almost no threshold settled at kappa 4 and 16 in 20 s, and a grid in which the rise from kappa 0.02 to 1 mostly follows the growth of the stand-alone cost.

**Finer follow-up (exploratory, decided after seeing the sweep; `fine.txt`, 8 pairs, up to 120 s per solve).** Least leaving cost, as an amount, at which a pair keeps half of the gain:
- a middle value (kappa 1 or 4) is certainly above both kappa 0.02 and kappa 16 in 2 of 8 pairs (base 301/4, tight 300/2);
- no dead zone is seen: in every cell with tight bounds, the smallest leaving cost already keeps some of the gain. At kappa 0.02 and 1 the kept share grows roughly in proportion to the leaving cost in most pairs;
- at kappa 16, 41 of 56 solves are still open, but the bounds already put the threshold below that at kappa 0.02 in 5 of 8 pairs.

**Conclusion.** The theorems and the two built instances in `theory/setup_scale.tex` stand. As a statement about instances not built for it, "hardest to hold at intermediate setup costs" is not supported, and dead zones were not found. It should not be the main claim of a paper.
Not tested: gamma > 0, and whether favours are repaid in hours or in setups.
