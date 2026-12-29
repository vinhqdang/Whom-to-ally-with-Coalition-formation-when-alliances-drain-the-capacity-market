"""Unprotected pair: each of the three pairs ends up together with probability 1/3 and splits its gain equally.
How often does placing stock still give an alliance that is protected and stable at signing, for some cost c?
The set of c is checked exactly: W is piecewise linear in c, so breakpoints, crossings and midpoints suffice."""
import numpy as np, itertools
from concurrent.futures import ProcessPoolExecutor
from theory_checks import PA,gain,tau,instance,stable
def job(a):
    kind,seed,n=a;r=np.random.default_rng(seed);un=ok=free=near=bad=0
    for _ in range(n):
        D,I=instance(r,kind);v=np.array([gain(D,I,i,j) for i,j,k in PA])
        if 2*v.max()>=v.sum()-1e-7: continue
        un+=1;T=np.array([tau(D,I,*p) for p in PA]);fl=(v+(v.sum()-v)/2)/3
        W=lambda c:np.array([max(fl[p],v[p]-c*T[p]) if np.isfinite(T[p]) else fl[p] for p in range(3)])
        good=lambda c:any(np.isfinite(T[p]) and v[p]-c*T[p]>fl[p]+1e-9 for p in stable(W(c)))
        lines=[[(fl[p],0.)]+([(v[p],T[p])] if np.isfinite(T[p]) else []) for p in range(3)]
        cs={0.}
        for L in itertools.product(*lines):
            for p in range(3):
                a0=sum(x[0] for x in L)-2*L[p][0];b=sum(x[1] for x in L)-2*L[p][1]
                if abs(b)>1e-12 and a0/b>0: cs.add(a0/b)
        for p in range(3):
            if np.isfinite(T[p]) and v[p]>fl[p]: cs.add((v[p]-fl[p])/T[p])
        cs=sorted(cs);cs+=[(x+y)/2 for x,y in zip(cs,cs[1:])]
        g=any(good(c) for c in cs);ok+=g;free+=good(0.)
        nr=max(v[p]/(v.sum()-v[p]) for p in range(3))>=.75-1e-9;near+=nr;bad+=g and not nr
    return kind,np.array([un,ok,free,near,bad])
if __name__=="__main__":
    K=("narrow","random","scarce")
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(job,[(k,100*q+s,400) for q,k in enumerate(K) for s in range(4)]))
    for k in K:
        u,o,f,n,b=sum(x[1] for x in R if x[0]==k)
        print(f"{k}: unstable {u}; rescued at some c {o/u:.3f}; rescued at c=0 {f/u:.3f}; ratio>=3/4 (necessary) {n/u:.3f}; violations {b}")
