# Novelty check: pairings that hold when plants may switch partners

Date of search: 2026-12-29. A targeted check, not a systematic review.

**Claim tested.** Many plants are paired; demand follows a scenario tree; at any node a plant may leave its partner
*for another plant* (not only to work alone). Is there a pairing with joint plans that nobody wants to break, and
what does keeping it cost?

## 1. Answer

- **Not found as a whole**, in operations research or in economics.
- **Every ingredient is published**, and three of them are close enough that the question itself cannot be the claim:
  one matching that is stable in every scenario; stability when partners can be changed over time; pairing when
  either side can quit in any state.
- The only part we did not find anywhere: the value a plant gets from a new partner depends on the **stock it
  carries when it switches**, and that stock is decided by the plan of the pair it leaves, with setups (integers).
  This is a statement about what we did not find in this search, not a proof of absence.

## 2. Closest works

| Work | Read | What it takes away | What it leaves |
|---|---|---|---|
| Rohith Reddy Gangam, Tung Mai, Nitya Raju, Vijay V. Vazirani, "Robust Stable Matchings: Dealing with Changes in Preferences", arXiv:2601.07959 | abstract, introduction, related work, model, result table, general algorithm | **one matching that is stable in every given instance**; when it exists, structure, algorithms | two-sided, rankings only, no money, no time, no values to compute |
| Shuichi Miyazaki, Kazuya Okamoto, "Jointly stable matchings", *J. Comb. Optim.* 38(2), 646-665, 2019, 10.1007/s10878-019-00402-4 | not read; as described by Gangam et al. | deciding whether a matching stable in two instances exists is NP-hard | as above |
| Haris Aziz, Péter Biró, Serge Gaspers, Ronald de Haan, Nicholas Mattei, Baharak Rastegari, "Stable Matching with Uncertain Linear Preferences", *Algorithmica* 82(5), 1410-1433, 10.1007/s00453-019-00650-0 | bibliographic record; as described by Gangam et al. | matchings stable for all or most realisations of uncertain preferences | as above |
| Ce Liu, "Stability in repeated matching markets", *Theor. Econ.* 18(4), 1711-1757, 2023, 10.3982/te4898 (read as arXiv:2007.03794v2) | abstract, introduction, related work, model, solution concept | **blocking pairs in a repeated setting, deviators look at what follows**; one-shot deviation principle | two-sided, one side lives one period, no money, no state carried over |
| Ettore Damiano, Ricky Lam, "Stability in dynamic matching markets", *Games Econ. Behav.* 52(1), 34-53, 2005, 10.1016/j.geb.2004.06.014 | bibliographic record; as described by Liu | long-lived agents whose pairs can be revised over time | two-sided, deterministic, no production |
| Morimitsu Kurino, "Credibility, efficiency, and stability: a theory of dynamic matching markets", *Jpn. Econ. Rev.* 71(1), 135-165, 10.1007/s42973-019-00004-z | bibliographic record; search summary | credible group stability over periods | as above |
| Sangram V. Kadam, Maciej H. Kotowski, "Multiperiod Matching", *Int. Econ. Rev.* 59(4), 1927-1947, 2018, DOI: TODO | search summary only | dynamic stability without commitment; says it extends to money and uncertainty | two-sided |
| Laura Doval, "Dynamically stable matching", *Theor. Econ.* 17(2), 687-724, 2022, 10.3982/te4187 | search summary only | stability when agents arrive over time, possibly at random | matches are irreversible |
| Gierlinger, Laczó, *Econ. J.* 128(613), 2003-2031, 10.1111/ecoj.12490 | see `novelty_check_v4.md` | who pairs with whom when either side can quit in any state | partner is chosen once; a quitter is alone afterwards |
| Dirk Krueger, Harald Uhlig, "Competitive risk sharing contracts with one-sided commitment", *J. Monet. Econ.* 53(7), 1661-1691, 2006, 10.1016/j.jmoneco.2005.07.019 | abstract only | **the outside option is a new contract with a competitor**, at no switching cost | agents against intermediaries, income shocks, no production |
| Pierre-André Chiappori, Alfred Galichon, Bernard Salanié, "The Roommate Problem Is More Stable than You Think", SSRN 10.2139/ssrn.1991460 | search summary only | one-sided pairing with money: a stable pairing may not exist; exists after cloning | static |
| Dolf Talman, Zaifu Yang, "A model of partnership formation", *J. Math. Econ.* 47(2), 206-212, 2011, 10.1016/j.jmateco.2011.02.003 | bibliographic record only | one-sided partnerships with money, condition for existence | static |
| Shih-Fen Cheng, Pang-Jin Tan, "Keeping the Core: Dynamic Fair and Stable Cost Sharing for Freight Forwarding", arXiv:2612.21596 | abstract, sections 1-6 | **stability kept at every step of a dynamic logistics game, at the least subsidy**; exact check without listing coalitions | grand coalition, money, members only join, no uncertainty tree |
| Alejandro Toriello, Nelson A. Uhan, "Dynamic linear programming games with risk-averse players", *Math. Program.* 163(1-2), 25-56, 10.1007/s10107-016-1054-y; and *Oper. Res. Lett.* 42(1), 82-84, 10.1016/j.orl.2013.12.005 | second: full text earlier; first: abstract | no coalition leaves in any period (strong sequential core), also for lot-sizing | grand coalition, money, linear |
| Xing Wang, Niels Agatz, Alan Erera, "Stable Matching for Dynamic Ride-Sharing Systems", *Transp. Sci.* 52(4), 850-867, 2018, 10.1287/trsc.2017.0768 | abstract and search summary | best matching with no blocking pair, by integer programming, in an operations setting | each matching round is static; values are easy to compute |

Also relevant: Jiehua Chen, Rolf Niedermeier, Piotr Skowron, "Stable Marriage with Multi-Modal Preferences", EC 2018, 10.1145/3219166.3219168
(stability in all layers); the "cost of stability" (least subsidy that makes a game stable; Bachrach et al. 2009, DOI: TODO).

## 3. Consequences

1. Not claimable: "a pairing stable in all scenarios", "stability when partners can be changed", "the least payment that
   keeps a pairing stable". All three exist.
2. With money between partners and no time, a stable pairing is a largest-total pairing whose linear relaxation has
   whole-number solutions; this is textbook. Our setting differs by time, stock and (if we keep it) no money.
3. What could be ours: the leaving value is itself a hard planning problem that starts from the stock the old pair's plan
   left behind. A joint plan can therefore make a partner less attractive to others, or more. Whether this gives a result
   that is more than "known idea, new setting" is open and must be tested on small cases first.
4. Existence will fail on some data (three plants that each prefer the next). The paper would need a rule for that
   case, and such rules (fewest blocking pairs, least subsidy) are known too.
5. To read in full before any claim: Kadam and Kotowski; Damiano and Lam; Krueger and Uhlig; Chiappori, Galichon, Salanié;
   Miyazaki and Okamoto; Wang, Agatz, Erera.
