"""grid runs, resumable: inventory_run.py OUT SECONDS n1,n2 SEEDS [PART PARTS]"""
import sys, os, json, time
from inventory import *
out,T,ns,K=sys.argv[1],float(sys.argv[2]),[int(x) for x in sys.argv[3].split(",")],int(sys.argv[4]); part,parts=(int(sys.argv[5]),int(sys.argv[6])) if len(sys.argv)>6 else (0,1); out+=f".{part}" if parts>1 else ""; t=time.time(); done=set(); q=-1
if os.path.exists(out): done={tuple(json.loads(l)["key"]) for l in open(out)}
for seed in range(K):
    for n in ns:
        for g in(.5,2.,8.):
            for f in(0.,100.):
                key=(n,seed,g,f)
                q+=1
                if key in done or q%parts!=part: continue
                if time.time()-t>T: sys.exit("time up, run again to continue")
                r=solve(Inst.random(n,seed,50.,g,f),tl=60); open(out,"a").write(json.dumps(dict(key=key,**{k:(float(v) if isinstance(v,(float,np.floating)) else v) for k,v in r.items()}))+"\n")
print("complete")
