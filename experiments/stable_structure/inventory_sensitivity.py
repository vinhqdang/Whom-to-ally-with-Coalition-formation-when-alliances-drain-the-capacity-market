"""sensitivity grid: 20 firms, transport x coordination x site cost, 10 seeds.  inventory_sensitivity.py PART PARTS SECONDS OUT ; resumable, run again until 'complete'
also counts how many groups of two or more firms the sufficient condition of the metric lemma certifies"""
import sys, os, json, time
from inventory import *
part,parts,T,out=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4]; out=f"{out}.{part}"; t0=time.time(); done=set()
if os.path.exists(out): done={tuple(json.loads(l)["key"]) for l in open(out)}
def certified(I,S):
    """sites are the firms' own locations, so I.d is the distance matrix between sites as well"""
    n=len(S); ph=I.phi[n]; t=np.arange(1,n)
    for j in range(I.m):
        if I.f[j]<ph-1e-9: continue
        x=2*np.cumsum(np.sort(I.d[S,j])[::-1])[:-1]                                             # for every size the subset with the largest transport cost is the critical one
        if all(((I.f[l]>=x+ph-1e-9)|(I.f[l]+t*I.d[j,l]>=x+t/n*(I.f[j]+ph)-1e-9)).all() for l in range(I.m) if l!=j): return True
    return False
K=[(20,seed,t,g,f) for seed in range(100,110) for t in(10.,50.,200.) for g in(.5,2.,8.,32.) for f in(0.,100.,400.)]
for key in K[part::parts]:
    if key in done: continue
    if time.time()-t0>T: sys.exit("time up, run again to continue")
    I=Inst.random(*key); r=solve(I,tl=60); G=[c for c in r["groups"] if len(c)>1]; r["pairs_or_more"]=len(G); r["certified"]=sum(certified(I,c) for c in G); r["phi_n"]=float(I.phi[-1])
    open(out,"a").write(json.dumps(dict(key=key,**{k:(float(v) if isinstance(v,(float,np.floating)) else v) for k,v in r.items()}))+"\n")
print("complete")
