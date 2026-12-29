# From three plants to very many: first look at a mean-field version

## 1. The old question disappears (proved, standard)
Identical plants, money allowed, v superadditive, h = max over group sizes of v(k)/k, reached at some finite size k.
Paying h to everybody satisfies every group. Since v(n) >= k floor(n/k) h >= (n-k+1) h, the shortfall is at most (k-1)h in total, so at most (k-1)h/n per plant.
So the empty core of the three-plant example is a small-group effect. This is a special case of known results on large games with effective small groups
(Myrna H. Wooders, "Large Games and Economies with Effective Small Groups", 1994, 10.1007/978-94-017-1656-7_14; seen through search results only).

## 2. Stock chosen before finding a partner: small loss
Model and numbers: `experiments/mean_field/first_look.py`. A plant gets only half of what its stock is worth to the pair, so it acts as if partnerships lasted half as long
(first-order condition c1'(q) + (lam/2 dl) c2'(2q) = 0, best is c1'(q) + (lam/dl) c2'(2q) = 0; checked by a separate best-reply computation).
Cost above the best: at most 0.39% in 20 settings, because expected cost is flat near its minimum. Not worth pursuing.

## 3. Partners switched because stock positions change: large loss in a middle range
Model: `experiments/mean_field/churn.py`. A plant flips between long and short; a pair is useful only when one is long and the other short; a plant in an idle pair may leave for a better one;
a new link costs f. Shares and gains checked against a 2,000-plant simulation (4 policies; agreement within about 0.004). 3,000 random parameter draws.
With no compensation to the partner left behind:
| link cost, in average lengths of a good spell | equilibrium has too much switching | gain lost, 90th percentile |
|---|---|---|
| 0-0.25 | 10% | 0.6% |
| 0.25-0.5 | 41% | 12% |
| 0.5-1 | 33% | 19% |
| above 1 | 0% | below 1% |
The median loss is 0 in every range. Compensation as modelled removes excess switching, but causes too little of it in 3-15% of cases when links are cheap.
"Best" means best among the four simple policies; mixed policies are not covered.

## 4. Novelty
- **Too much switching in matching with search by matched agents is known**: Kenneth Burdett, Ryoichi Imai, Randall Wright, "Unstable Relationships" (10.2202/1534-6021.1102 or a later version in the
  same journal family, 2004; exact version TODO; abstract only): too much turnover in every equilibrium. Section 3 alone is therefore not new.
- Quanyan Zhu, "Exit-and-Join Dynamics and Equilibrium in Continuum Cooperative Games", arXiv:2606.28824 (abstract): mean-field dynamics of leaving and joining groups, with switching costs. Must be read.
- "Optimal Matching Strategies in Two-sided Markets: A Mean Field Approach", arXiv:2509.26531 (title and abstract start only; authors TODO).
- Not found in a few searches: a mean-field game in which **stock decides how often partners are changed**. This is a thin check, not a novelty claim.

## 5. What could be ours (conjecture, nothing proved)
A larger buffer makes a plant flip less often, so its partnership lasts longer. The partner gains from this but does not pay for it, so plants may hold too little buffer and switch too much.
Then stock is again what keeps alliances together, now in a large market. Section 2 warns that losses may be small; the size must be measured before any theory.
