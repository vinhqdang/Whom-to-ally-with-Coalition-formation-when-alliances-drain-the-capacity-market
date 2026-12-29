"""grid runs, resumable: inventory_run.py OUT SECONDS n1,n2 seeds"""
import sys, os, json, time
from inventory import *
out,T,ns,K=sys.argv[1],float(sys.argv[2]),[int(x) for x in sys.argv[3].split(",")],int(sys.argv[4]); t=time.time(); done=set()
if os.path.exists(out): done={tuple(json.loads(l)["key"]) for l in open(out)}
for seed in range(K):
    for n in ns:
        for g in(.5,2.,8.):
            for f in(0.,100.):
                key=(n,seed,g,f)
                if key in done: continue
                if time.time()-t>T: sys.exit("time up, run again to continue")
                r=solve(Inst.random(n,seed,50.,g,f),tl=60); open(out,"a").write(json.dumps(dict(key=key,**{k:(float(v) if isinstance(v,(float,np.floating)) else v) for k,v in r.items()}))+"\n")
print("complete")
