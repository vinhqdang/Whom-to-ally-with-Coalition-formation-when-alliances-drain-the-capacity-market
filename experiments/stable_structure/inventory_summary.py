import json, sys, numpy as np, collections
D=collections.defaultdict(list)
for p in sys.argv[1:]:
    for l in open(p): d=json.loads(l); D[d["key"][0]].append(d)
print("firms games | LP solved | cheapest found: unstable, undecided | gap % to the bound: below 0.001, median, max | extra cost of stability % max | saving vs alone %, vs all together % (median) | largest group (median) | seconds: median, max")
for n,L in sorted(D.items()):
    a=lambda f:np.array([f(d) for d in L],float); g=np.maximum(a(lambda d:100*(d["stable"]-d["lp"])/d["stable"]),0)
    print(f"{n:4d} {len(L):4d} | {int(a(lambda d:d['lp_exact']).sum())} | {int(a(lambda d:d['cheapest_found_unstable']>0).sum())}, {int(a(lambda d:d['undecided']>0).sum())} | {(g<1e-3).sum()}, {np.median(g):.3f}, {g.max():.3f} | {a(lambda d:100*(d['stable']/d['cheapest_found']-1)).max():.4f} | {np.median(a(lambda d:100*(1-d['stable']/d['alone']))):.1f}, {np.median(a(lambda d:100*(1-d['stable']/d['together']))):.1f} | {np.median(a(lambda d:d['sizes'][0])):.0f} | {np.median(a(lambda d:d['time'])):.1f}, {a(lambda d:d['time']).max():.1f}")
