"""Exhaustive check of cg.py on small games: best structure, best stable structure, LP over all coalitions, LP over coalitions with a nonempty core."""
import sys, itertools, time
import numpy as np
from cg import *
t=time.time(); bad=0; k=0; emp=0
for al in(float(sys.argv[2]),):
    for n in(int(sys.argv[3]),):
        for seed in range(100,100+int(sys.argv[1])):
            G=Game.random(n,al,seed) if seed%2 else Game.random(n,al,seed,m=6,q=.7,rho=.5); C=[c for z in range(1,n+1) for c in itertools.combinations(range(n),z)]; v=[G.v(c) for c in C]; ok=[G.core(c) is not None for c in C]; emp+=ok.count(False)
            def best(use):
                f=[0.]+[-np.inf]*(2**n-1); D={sum(1<<i for i in c):x for c,x,o in zip(C,v,ok) if o or not use}
                for M in range(1,2**n):
                    low=M&-M; s=M
                    while s:
                        if s&low and s in D: f[M]=max(f[M],D[s]+f[M^s])
                        s=(s-1)&M
                return f[-1]
            a,b=best(False),best(True); la=rmp(C,v,n)[0]; I=[i for i,o in enumerate(ok) if o]; lb=rmp([C[i] for i in I],[v[i] for i in I],n)[0]
            r=solve(G,k0=3,tl=60,log=lambda *x:None); k+=1
            e=abs(la-lb)>1e-6 or abs(r["lp"]-la)>1e-6 or not r["proved"] or abs(r["stable_value"]-b)>1e-6
            if e or a>b+1e-6: print("MISMATCH" if e else "stability costs",n,al,seed,"best",a,"best stable",b,"LP all",la,"LP nonempty core",round(lb,4),"algorithm",r["lp"],r["stable_value"],r["proved"])
            bad+=e
print(f"{k} games, {bad} mismatches, {emp} coalitions with an empty core, {time.time()-t:.0f}s")
