# Novelty check: bounds on the price of stability

| Statement in `theory/price_of_stability.tex` | Status |
|---|---|
| Upper bound H_m for nondecreasing costs | **Known in substance.** Chi-Kin Chau, Khaled Elbassioni, "Quantifying Inefficiency of Fair Cost-Sharing Mechanisms for Sharing Economy", arXiv:1511.05270, IEEE Trans. Control of Network Systems, 10.1109/TCNS.2017.2763747 (main theorems and proofs read). Theorem 2: every partition stable under equal split costs at most H_K times the optimum. Theorem 8: such a partition exists. If no group blocks under equal split, equal split is in the core of each group, so our bound follows. |
| Weighted greedy step, proportional payments | Close to their Theorems 3 and 9 (proportional split, log K + 2). |
| Logarithmic lower bound | Different from theirs. Their example is a bad partition for equal split; ours bounds **every** partition with nonempty cores, whatever the cost split. The set system is the standard integrality-gap example for set cover. Not found elsewhere. |
| Stable iff size <= the size with least average cost; leftovers cause instability | **Known idea**: the "integer problem" in club theory. Suzanne Scotchmer, Myrna Wooders, J. Public Economics 34, 1987, 159-173; Suzanne Scotchmer, "Local public goods and clubs", handbook chapter 29 (both searched by keyword, passages read). They say the core is typically empty and the loss is small in large populations. |
| 5/4 bound for equal firms, sharp | Not found. No worst-case ratio in the two club papers above (keyword search). |
| Group stable if coordination cost <= site cost | Not in Moshe Dror, Bruce Hartman, "Shipment consolidation: who pays for it and how much?", Management Science 53(1), 2007, 78-87, 10.1287/mnsc.1060.0607 (author version of 11 May 2005, 6 pages, read in full; proofs are in a 2004 working paper, not seen). |
| Constant 1+sqrt(5), one site or no site costs | Not found. Chau and Elbassioni name it as open whether specific problems do better than log K (Section IX); they have hotel rooms, taxis and passes, not warehouses. |
| Constant bound for metric distances with site costs (Theorem `const`) and the sufficient condition for stability (Lemma `metric`) | Not found for partitions into groups with nonempty cores. Nearest: Michel Goemans, Martin Skutella, "Cooperative facility location games" (core of the grand coalition nonempty iff the linear relaxation has no gap; search summary only, not read); cost of stability of metric facility location for the grand coalition with subsidies (Meir, Bachrach, Rosenschein); Martin Hoefer, "Strategic cooperation in cost sharing games", IJGT 42(1), 2013, 29-53: approximate strong equilibria for metric facility location (abstract level). |

Lot-sizing application: Elham Razghandi, Hannan Amoozad Mahdiraji, Mohammadreza Mehregan, Jose Arturo Garza-Reyes, "Optimal coalition structures in supply chains: a cooperative game approach to economic lot-sizing in emerging markets", Operations Management Research 19, 51, 2026, 10.1007/s12063-026-00616-w (model section read, rest searched by keyword). They pick a partition and least-core payments by one mixed-integer model over listed coalitions, for six retailers. Coordination cost is only discussed. No bound on the cost of stability, no site choice, no theorem of our kind.

Limits: web search and partial reading. "Not found" is not proof of novelty.

## Dror and Hartman: what it contains and why it matters

Joint ordering with a shared fixed order cost a and own costs s_i; group cost sqrt(2a h(S)(1+theta(S))). Theorem 2: if no subset of a group is cheaper when split ("inseparable"), the core is nonempty. If the shared cost is too small the group becomes separable and the core is empty. No coordination cost, no choice of site, no bound on the cost of stability.

Contrast with our model: with a coordination cost their theorem fails. Equal firms, one site, K=0, F=1, k>=3 firms, phi(k) slightly above F: splitting any group of t<=k firms into parts a,b saves at most g*a*b - F <= g*k^2/4 - F < 0, so the group is inseparable, but phi(k)>F, so its core is empty (Proposition 1). "Worth staying together" no longer implies "can be kept together".
