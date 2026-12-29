# Stock position as a tool to keep a pairing stable: check of the maths and of novelty

Date: 2026-12-29. A targeted check, not a systematic review.

**Idea tested.** Each plant has at most one partner, partners may pay each other, partners are chosen before demand is
known. Moving stock between the two plants of a pair leaves that pair's cost unchanged but changes what each could
gain with an outsider, so it can turn "no stable pairing" into "stable".

## 1. The maths

C_T(z) = E[(D_T - z)^+]. With I_A = x, I_B = S - x, and C outside, AB is stable iff
Delta(x) = C_AC(x + I_C) + C_BC(S - x + I_C) - C_AB(S) - 2 C_C(I_C) >= 0.

- The three-plant example is correct (recomputed). Delta is convex, so its maximum is at an end of the feasible interval: correct.
  It is a one-line consequence of convexity and will not carry a paper alone.
- **Not always possible.** If C holds enough stock to cover both partners (C_AC = C_BC = C_C = 0), Delta(x) = -C_AB(S) for every x: no
  move helps as soon as the pair has any expected shortage. Example in `random_stock.py`: all three pairs worth 2, margin -2 for every x.
- **Often possible.** Exploratory data, 5 equally likely demand scenarios, integer stock moved freely inside the best pairing:

| data | no stable pairing at start | of these, fixed by moving stock |
|---|---|---|
| 3 plants, stock = mean demand (two designs, 20000 draws each) | 39% | all (7826 and 7874 cases) |
| 3 plants, random stock (30000 draws) | 36% | 98.6% |
| 5 plants, random stock (1200 draws) | 56% | 99.6% (even-numbered moves only) |

  So with free moves the "price of stability" is almost always zero in this model; it can only become interesting with limits
  on moving stock, transport cost, setups or capacity.

## 2. The main gap: timing

The example compares gains *after* the move. Before the move, A and C (or B and C) can sign the same deal as A and B, and every pair is
still worth 2/3. At the signing stage the best pairing is worth 2/3 and the fractional one 1, so there is still no stable pairing.
The move does not remove the instability; it helps only a pair that is **already committed** when the move is made.
Also, after the move A alone would cost 4/3 instead of 2/3. With u_A = 1/3 its cost is 1, worse than 2/3, so B must pay A
between 1/3 and 1 at the time of the move, and A becomes dependent on B.

A sound version needs a stated order of events: pair commits for one period, stock is positioned, then partners may switch.
The question becomes when a pair that was worth forming can protect itself, and who bears the dependence.

## 3. Closest works

| Work | Read | What it takes away | What it leaves |
|---|---|---|---|
| Xin Fang, Soo-Haeng Cho, "Stability and Endogenous Formation of Inventory Transshipment Networks", *Oper. Res.* 62(6), 1316-1334, 2014, 10.1287/opre.2014.1324 | main text in full (author version), proofs not checked | stock first, network later; stability depends on residual amounts (Prop. 2, 3: a hub that can cover all others is stable under one sharing rule) | stock is never used to create stability; no one-partner limit; links form after demand is known; see section 5 |
| Daniel Granot, Greys Sošić, "A Three-Stage Model for a Decentralized Distribution System of Retailers", *Oper. Res.* 51(5), 771-784, 2003, 10.1287/opre.51.5.771.16749; Greys Sošić, *Manage. Sci.* 52(10), 1493-1508, 2006, 10.1287/mnsc.1060.0558 | abstracts | stock chosen before sharing; stability of the sharing group | grand coalition, no single-partner limit |
| Luiz Carpizo, Timo Hiller, "The Organization of Reserve Capacity", arXiv:2612.24960 (Dec 2026) | introduction, model, main result | **uneven reserves and who links to whom arise together**; names inventory sharing as an application | no side payments, links are one-directional, no single-partner limit, no existence problem of the matching kind |
| Harold L. Cole, George J. Mailath, Andrew Postlewaite, "Efficient Non-Contractible Investments in Finite Economies", *B.E. J. Theor. Econ.* 1(1), 2001, 10.2202/1534-5963.1005 | abstract | **investment before matching changes outside options and the split** | two sides, so a stable matching always exists |
| Thomas Hellmann, Veikko Thiele, "Partner Uncertainty and the Dynamic Boundary of the Firm", *AEJ: Micro* 9(4), 277-302, 2017, 10.1257/mic.20160016 | abstract | owners may change partners after investing; inefficient leaving and inefficient holding | asset ownership, no stock |
| Matthew Gerstbrein, Laura Sanità, Lucy Verberk, "Stabilization of Capacitated Matching Games", arXiv:2211.12179; Zhuan Khye Koh, Laura Sanità, *Math. Oper. Res.* 45(4), 1318-1341, 2020, 10.1287/moor.2019.1034; Takehiro Ito et al., *Theor. Comput. Sci.* 677, 69-82, 2017, 10.1016/j.tcs.2017.03.020 | first: main parts; others: abstract or as cited | stable iff best matching = best fractional matching; **stabilising a matching game at least change** (remove plants, links) | weights are given |
| Karthekeyan Chandrasekaran, Corinna Gottschalk, Jochen Könemann, Britta Peis, Daniel Schmand, Andreas Wierz, "Additive stabilizers for unstable graphs", *Discrete Optim.* 31, 56-78, 10.1016/j.disopt.2018.08.003 (read as arXiv:1608.06797) | introduction, model, structure results | **stabilising by changing edge weights**, hard to approximate | weights raised one by one by an outside subsidy, not produced by a decision at the plants |
| Kimmo Eriksson, Johan Karlander, *Int. J. Game Theory* 29(4), 555-569, 2001, 10.1007/s001820000058 | bibliographic record | one-sided matching with money: when a stable outcome exists | static |
| Alfred Müller, Marco Scarsini, Moshe Shaked, "The Newsvendor Game Has a Nonempty Core", *Games Econ. Behav.* 38(1), 118-126, 2002, 10.1006/game.2001.0854 | bibliographic record | pooling by everybody is always stable | no single-partner limit |

**Not found:** a matching game whose edge weights come from stock positions, where stock is moved to make a pairing stable.

## 4. Verdict

Better than the previous direction: one concrete effect, a clean gap in the stabilisation literature (weights are always given or
subsidised one by one). Not ready to claim. Before any larger work:
1. fix the order of events (section 2) and see whether the effect survives at the signing stage;
2. read Fang and Cho in full (done, section 5);
3. see what replaces "almost always free" once moving stock is limited, costly or tied to setups.

## 5. Fang and Cho (2014), read in full (main text)

- Order of events: each firm chooses stock alone; demand is seen; links form (section 5 of the paper); goods are shipped. No commitment before demand.
- Proposition 1: with dual prices, **every given network is stable for every residual demand and supply**. Stability fails only under the
  marginal-contribution rule. Proposition 4: under that rule only a line network is stable for all amounts.
- Propositions 2 and 3: sufficient conditions on residual amounts (one plant, or the hub, covers all the others).
- Section 6 takes up stock choice when links are endogenous, but only asks for a sharing rule that makes the first-best stock an equilibrium
  (Corollaries 2, 3). It does not ask how stock changes who stays with whom. Future work listed: sequential announcements, repeated
  interaction, other stability notions. Not stock as a stabiliser.

**What this means for us.**
1. The gap "stock placed on purpose to keep a pair together" is not taken by this paper.
2. **It exposes our key assumption.** With money and no limit on group size, sharing by everybody is stable whatever the stock, so our instability
   comes only from "one partner per plant". That limit needs a real reason (exclusive contracts, qualification cost, antitrust, setup of links);
   without one a reviewer can answer "let all three share".
3. "Stability depends on stock amounts" cannot be claimed as new.
4. Still to read: Behzad Hezarkhani, Wieslaw Kubiak, "Transshipment prices and pair-wise stability in coordinating the decentralized transshipment
   problem", 2010 conference paper, DOI TODO. Fang and Cho describe it as a two-sided matching between plants with surplus and plants with shortage.
