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
def ties(I,pi):
    """some site has two crossing points within rounding distance, as in sweep"""
    a,b=np.triu_indices(I.n,1); ds=I.s[a]-I.s[b]; out=False
    for j in range(I.m):
        y=I.d[:,j]-pi
        with np.errstate(divide="ignore",invalid="ignore"): th=(y[b]-y[a])/ds
        T=np.sort(th[np.isfinite(th)&(th>0)]); out|=bool(np.any(np.diff(T)<=1e-12*T[1:]))
    return out
# small integers: many values cross at the same point
r=np.random.default_rng(3); bad=tied=0
for _ in range(4000):
    n=int(r.integers(3,8)); q=int(r.integers(2,5)); s=r.integers(1,q+1,n).astype(float); d=r.integers(0,q+1,(n,2)).astype(float); k=np.arange(n+1); I=Inst(s,d,r.integers(0,3,2),float(r.choice([0,1,3,6])),r.choice([0,.5,1])*k*(k-1)/2); pi=r.integers(0,2*q+1,n).astype(float); tied+=ties(I,pi)
    bad+=price(I,pi)[0]>1e-9+min(I.c([i for i in range(n) if m>>i&1])-sum(pi[i] for i in range(n) if m>>i&1) for m in range(1,1<<n))
print(f"4000 degenerate pricing problems: {bad} mismatches; {tied} with tied crossings")
