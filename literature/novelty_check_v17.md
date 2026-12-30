# Check of nearby work, read in full or in the parts named

| Work | What it shows | Consequence |
|---|---|---|
| Bachrach et al. 2018, JAIR 63, 987-1023, doi 10.1613/jair.1.11270 (appendix A read) | Prop. 29: for monotone subadditive cost games the recoverable share is at least 1/(ln n+1), asymptotically tight; Thm 27 (after Deng et al. 1999): share = 1/integrality gap for set cover games; bounds extend to a best coalition structure | Closest result to the ln n theorem. It measures a subsidy, not the cost of a stable partition without subsidy. In our example the subsidy needed is arbitrarily small. Cited, difference explained. The logarithm must not be presented as surprising. |
| Hoefer 2013 (arXiv 1003.3131, read) | set cover and facility location: strong equilibrium exists iff no integrality gap; strong price of anarchy 1 | matches our statement on global stability, which is presented as known in substance |
| Besson Niebles et al. 2025 (arXiv 2512.01470, read) | subsidies and approximate semicore for travelling salesman games, one grand coalition | no overlap |
| Bouchery, Hezarkhani, Stauffer 2022, doi 10.1016/j.trb.2022.08.007 (open version, searched for core and stability, main results read) | platoon formation and cost shares, core may be empty | no bound on the cost of stable partitions |
| Vazirani, Approximation Algorithms, Example 13.4 (read) | n=2^k-1, fractional cover 2n/(n+1), integral cover k | citation confirmed |

## Added after reading the publisher versions

- Cardinal and Hoefer 2010 (introduction, results table and statements of the theorems on the price of stability read): price of stability of Nash equilibria, not of core-stable partitions. It is 1 if every player has one client (Theorem 5 for covering), up to k-1 for covering and k-2 for metric facility location when players own several clients. No overlap with the bounds 5/4, 2, 14; cited, difference explained.
- Guha and Khuller 1999, Section 5: a family of metric instances (distances c and 3c) whose integral cost is up to 1.463 times the fractional cost. **Our metric lower bound therefore rests on a known integrality gap.** New is only the additional site that turns it into a price of stability. The paper now says so. The hardness statement assumes that NP is not in DTIME(n^O(log log n)).
- Lovasz 1975, Corollary 2: integral cover <= (1+1/2+...+1/d) fractional cover. Citation confirmed.
- Deng, Ibaraki, Nagamochi 1999: publisher version not available. The statement we use (core nonempty iff the linear program has an integral optimum) is quoted in the same form by Hoefer, by Cardinal and Hoefer, by Bachrach et al. and by Bouchery et al.
