# Novelty check: choosing pairs of plants whose alliance holds in every scenario

Date of search: 2026-12-29. A targeted check, not a systematic review.

**Claims tested.** (a) Problem: pair up plants so that total saving is largest and no plant wants to leave its pair at any node of the demand tree;
the value of a pair is itself a hard lot-sizing problem. (b) Method: find the optimal pairing exactly without solving every pair.

## 1. Answer

- **(b) as a general idea is not new.** Exact matching that computes a cost only when cheap bounds cannot rule it out is published (Abeywickrama, Liang, Tan 2021).
- **(a) was not found** as a combination. All its parts are known.
- What could still carry a contribution: the model, plus bounds and an algorithm that use the structure of this problem and clearly beat the general method.

## 2. Closest works

| Work | Read | What it takes away | What it leaves |
|---|---|---|---|
| Tenindra Abeywickrama, Victor Liang, Kian-Lee Tan, "Optimizing bipartite matching in real-world applications by incremental cost computation", *PVLDB* 14(7), 1150-1158, 2021, 10.14778/3450980.3450983 (short version: *SIGMOD Record* 51(1), 51-58, 2022, 10.1145/3542700.3542713) | full text: problem, bounds, refinement rules | **exact optimal matching, exact cost computed only when a lower bound demands it**; works for any cost with a cheap bound | two-sided matching; costs are shortest paths; a cost is either computed in full or not at all |
| Romaric Duvignau, Noël Gillet, Ralf Klasing, "Greediness is not always a vice: Efficient Discovery Algorithms for Assignment Problems", arXiv:2410.09434 | introduction, related work, result table | matching with weights that are costly to query, few queries; motivated by grouping energy partners | approximation, not optimality; two-sided |
| Romaric Duvignau, Vincenzo Massimiliano Gulisano, Marina Papatriantafilou, Ralf Klasing, "Geographical Peer Matching for P2P Energy Sharing", *IEEE Access* 13, 9718-9738, 10.1109/access.2024.3524091 | abstract only | choosing sharing partners when computing the gain is costly | no leaving, no setups |
| Hyunwoo Lee, Robert Hildebrand, İ. Esra Büyüktahtakın, "Cooperative Integer Programming Games: Core Stability and Optimal Coalition Structures", arXiv:2609.11116 | full text (notes in `lee2026_cipg.md`) | **coalition values are integer programs, best partition, stability, only few values computed** | money inside a coalition, one period, no uncertainty; proven optimal up to 16 players |
| Nihat Öner, Gültekin Kuyzu, "Core stable coalition selection in collaborative truckload transportation procurement", *Transp. Res. E* 154, 102447, 2021, 10.1016/j.tre.2021.102447 | abstract only | exact branch-and-price for a stable coalition with a hard cost function | one coalition, money, deterministic |
| Mario Guajardo, Mikael Rönnqvist, "Operations research models for coalition structure in collaborative logistics", *EJOR* 240(1), 147-159, 10.1016/j.ejor.2014.06.015 | bibliographic record; described in Lee et al. | models that choose the partition | stability checked per structure |
| Sihem Ben Jouida, Mario Guajardo, Walid Klibi, Saoussen Krichen, "Profit maximizing coalitions with shared capacities in distribution networks", *EJOR* 288(2), 480-495, 10.1016/j.ejor.2020.06.005 | abstract only | who should share capacity | money, no leaving over time |
| Mostafa Parsa, Dan I. Andersson, Patrik Jönsson, Yaser Malekian, "Optimizing a partnership structure for horizontal collaboration in logistics", *Optim. Eng.* 27(2), 1035-1086, 10.1007/s11081-025-10037-6 | abstract only | partnership structure with stable coalitions | replenishment, money |
| Gierlinger, Laczó, "Matching to Share Risk without Commitment", *Econ. J.* 128(613), 2003-2031, 10.1111/ecoj.12490 | see `novelty_check_v4.md` | **who pairs with whom when either side can quit in any state** | income sharing, no production, no optimisation method |

Related areas: optimisation with costly queries (spanning trees and matroids, e.g. arXiv:2512.17116); kidney exchange with few tests
(Blum et al., 10.1287/opre.2019.1856). We found no exact method there for general (one-sided) matching with interval weights, but did not search exhaustively.

## 3. Consequences

1. "We need not solve all pairs" must not be the claim. The general lazy method is a **baseline** that must be coded and beaten.
2. Three parts may be ours, each to be proven or measured: bounds on the durable gain of a pair from the two single-plant problems; stopping a pair's
   solve early, as soon as its interval is enough to decide the matching; both inside one exact method.
3. "No plant wants to leave" covers leaving to work alone. Two plants may still prefer each other to their partners. Either add this
   stability condition or state plainly that it is not covered.
4. Before submission, read in full: Öner and Kuyzu; Ben Jouida et al.; Parsa et al.; Guajardo and Rönnqvist; Duvignau et al. (IEEE Access).
