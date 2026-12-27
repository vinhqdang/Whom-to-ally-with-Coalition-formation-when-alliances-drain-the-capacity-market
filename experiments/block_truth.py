"""Solve every block at every tick, each solve independent of the others (no warm starts). Usage: N SEED PART PARTS
Row per block: [S, V(0) sum, [[value, bound, Q, seconds] per tick]]. Gap 1e-4."""
import dataclasses, itertools, json, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
from ally.bnb import solve_bnb
from ally.instance import CONFIGS, generate
N, seed, part, parts = map(int, sys.argv[1:]); cfg = CONFIGS["base"]; inst = generate(dataclasses.replace(cfg, N=max(cfg.N, N)), seed)
zero = [solve_bnb(inst, [i], 0.)["bound"] for i in range(N)]; rows = []
B = [S for n in range(1, 5) for S in itertools.combinations(range(N), n)]
for S in B[part::parts]:
    z = [solve_bnb(inst, S, d) for d in cfg.grid]; rows.append([S, sum(zero[i] for i in S), [[x["value"], x["bound"], x["Q"], x["time"]] for x in z]])
out = ROOT / "results" / "lazy_range"; out.mkdir(parents=True, exist_ok=True)
(out / f"truth_N{N}_s{seed}_{part}of{parts}.json").write_text(json.dumps(rows))
