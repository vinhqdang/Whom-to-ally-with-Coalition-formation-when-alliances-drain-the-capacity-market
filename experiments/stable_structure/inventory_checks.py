"""pricing, LP, best and best stable partition against exhaustive search on small games"""
import itertools, time
import numpy as np
from inventory import *
t=time.time(); bad=k=emp=cost=0
for seed in range(24):
    r=np.random.default_rng(1000+seed); n=int(r.integers(6,9)); I=Inst.random(n,seed,r.choice([20,80,200]),r.choice([0,3,8]),r.choice([0,40,120])); C=[c for z in range(1,n+1) for c in itertools.combinations(range(n),z)]; v=np.array([I.c(c) for c in C])
    for _ in range(20):
        pi=r.uniform(0,1.6)*r.random(n)*v[:n]; b=min(x-pi[list(c)].sum() for x,c in zip(v,C)); k+=1; bad+=abs(price(I,pi)[0]-b)>1e-6
    def lpall(idx,m): return linprog(v[idx],A_eq=mat([C[i] for i in idx],n)[m],b_eq=np.ones(len(m)),bounds=(0,None),method="highs").fun
    ok=np.array([lpall([i for i,x in enumerate(C) if set(x)<=set(c)],list(c))>v[q]-1e-7 for q,c in enumerate(C)]); emp+=(~ok).sum()
    def best(use):
        D={sum(1<<i for i in c):x for c,x,o in zip(C,v,ok) if o or not use}; f=[0.]+[np.inf]*(2**n-1)
        for M in range(1,2**n):
            low=M&-M; s=M
            while s:
                if s&low and s in D: f[M]=min(f[M],D[s]+f[M^s])
                s=(s-1)&M
        return f[-1]
    a,b=best(0),best(1); cost+=b>a+1e-6; L=lpall(range(len(C)),range(n)); L2=lpall(list(np.flatnonzero(ok)),range(n)); x=solve(I); e=[abs(L-L2)>1e-6,abs(x["lp"]-L)>1e-4,abs(x["stable"]-b)>1e-5]; bad+=any(e)
    if any(e): print("MISMATCH",seed,n,L,L2,x["lp"],a,b,x["stable"])
print(f"{k} pricing problems and 24 games: {bad} mismatches; {emp} groups with an empty core; stability raises the cheapest cost in {cost} games; {time.time()-t:.0f}s")
