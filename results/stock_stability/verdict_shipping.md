# Shipping cost added (three plants): does low cost conflict with stability?

Model: `theory/link_costs.tex` plus a shipping cost s_ij per unit (a missing unit costs 1). The supplier splits whole units; stock then stays.
Conflict = no cheapest split has a nonempty core. Reading fixed before the first run: common means at least 10% of a natural family.
The first run used 25 instances per seed and cell; sizes were then raised, and `ship_robust` and `ship_gap` were added after seeing it.

| Family (shipping cost 0.5) | Conflict | Extra cost of stability when they conflict (mean) |
|---|---|---|
| free shipping, any family | 0% | - |
| identical plants, equal shipping cost, 240 scenarios | 58% | 3.2% |
| means +-10% | 39% | 1.7% |
| means +-20% | 13% | 1.6% |
| means +-30% | 1% | 2.4% |
| shipping costs +-10% | 15% | 1.3% |
| shipping costs +-20% | 0.2% | 1.2% |
| both +-20% | 4% | 1.1% |
| clearly different plants, 30 scenarios | 2.8% | 1.4% |

- Not a rounding effect: 35-38% with units cut in 1, 2 or 3 parts (30 scenarios). More scenarios raise the rate for similar plants (6% to 44%), because sampling noise makes similar plants look different.
- Shipping formula and core test checked against linear programs: 200 checks, no mismatch.
- Rates are averages over four link costs (0.2, 0.4, 0.6, 0.8 of the best pair gain), so they depend on that choice.

**Verdict.** The answer splits: common among near-identical plants at near-equal distances, rare otherwise. The need for symmetry is narrow (about +-20% in size, +-10% in shipping cost) and
the price is usually 1-3%. That does not justify a general algorithm for "stable stock allocation". At most a short theoretical paper on similar members, subject to reading Hezarkhani and Kubiak (2013), who already treat identical plants with link costs.
Not tested: more than three plants.
