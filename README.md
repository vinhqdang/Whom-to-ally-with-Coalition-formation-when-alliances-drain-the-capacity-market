# Whom to ally with: warehouse sharing groups that hold together

Manuscript, proofs, code and results on the price of stability in warehouse sharing.

- `paper/warehouse_sharing_stability.pdf`: manuscript. `paper/body.tex` is the text; `sh paper/make.sh` copies the statements and proofs from `theory/price_of_stability.tex` and compiles.
- `theory/price_of_stability.tex`: theorems and proofs.
- `experiments/stable_structure/`: code. `results/stable_structure/`: stored results.

Python 3.13, NumPy 2.5.3, SciPy 1.18.1, Numba 0.68.1, Matplotlib. From `experiments/stable_structure`:

```bash
python3 inventory_checks.py                                   # pricing and small games against exhaustive search
python3 theory_checks.py 1000                                 # numerical checks of the theorems
python3 metric_checks.py 2000 1
python3 onesite_checks.py 1000 1                               # each step of the proof of the 5/4 bound for one site
python3 gap_checks.py                                         # lower bounds: set cover, metric distances, parts of a group
python3 exact.py 0 1 100000 OUT                               # set A, 14 firms, exact
python3 inventory_sensitivity.py 0 1 100000 OUT               # set B, 20 firms
python3 inventory_run.py OUT 100000 10,20 30                  # set C, 10 and 20 firms
python3 inventory_run.py OUT 100000 40,60,100 3               # set C, 40 to 100 firms
python3 sites.py run 0 1 OUT                                  # set D, sites with different costs, 14 firms, exact
python3 sites.py margins 0 1 OUT                              # margins of the stability tests in sets A and D
```

Runs append to `OUT` and can be resumed. Tables, numbers and Figure `onesite` come from `python3 experiments/stable_structure/paper_assets.py`, all other figures from `python3 experiments/stable_structure/paper_figures.py`; run both in the root folder. Games are defined by their random seeds.

The other folders hold earlier work that the manuscript does not use.
