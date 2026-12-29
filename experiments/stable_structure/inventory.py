"""Which firms should share a warehouse so that no group breaks up?
Cost of a group S:  c(S) = min over sites j of [ f_j + sum_{i in S} d_ij ] + K*sqrt(sum_{i in S} s_i) + phi(|S|),  s_i = demand variance (independent demands), phi = coordination cost.
Set-partitioning LP by column generation.  Pricing min c(S)-pi(S) is exact and polynomial: for fixed site and size the objective is concave and increasing in the variance sum, so some
theta > 0 makes the best S the k smallest values of d_ij - pi_i + theta*s_i; all orders between consecutive crossing points are tried."""
import sys, time, json, itertools
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix
from numba import njit
class Inst:
    def __init__(S,s,d,f,K,phi): S.s,S.d,S.f,S.K,S.phi=np.asarray(s,float),np.asarray(d,float),np.asarray(f,float),float(K),np.asarray(phi,float); S.n,S.m=S.d.shape
    def c(S,C): C=list(C); return float((S.f+S.d[C].sum(0)).min()+S.K*np.sqrt(S.s[C].sum())+S.phi[len(C)])
    def sub(S,C): C=list(C); return Inst(S.s[C],S.d[C],S.f,S.K,S.phi[:len(C)+1])
    @staticmethod
    def random(n,seed,t,g,f):
        """firms in the unit square, demand sd U(10,100), every firm's own site can host the warehouse; t: transport cost per unit distance, g: coordination cost per pair of members"""
        r=np.random.default_rng(seed); X=r.random((n,2)); sd=r.uniform(10,100,n); D=np.sqrt(((X[:,None]-X[None])**2).sum(2))*t; k=np.arange(n+1); return Inst(sd**2,D,np.full(n,float(f)),1.,g*k*(k-1)/2)
@njit(cache=False)
def sweep(y,s,f,K,phi,A,B,T):
    """one site: for every size k the best value over theta>0 and its set.  Between crossing points only two neighbours swap, so each event costs O(1)."""
    n=len(y); o=np.argsort(s,kind="mergesort"); o=o[np.argsort(y[o],kind="mergesort")]; pos=np.empty(n,np.int64); Y=np.zeros(n+1); V=np.zeros(n+1); best=np.empty(n+1); sets=np.zeros((n+1,n),np.int64); miss=0
    for q in range(n): pos[o[q]]=q; Y[q+1]=Y[q]+y[o[q]]; V[q+1]=V[q]+s[o[q]]
    best[0]=np.inf
    for k in range(1,n+1): best[k]=f+Y[k]+K*np.sqrt(V[k])+phi[k]; sets[k,:k]=o[:k]
    for e in range(len(T)):
        i,j=A[e],B[e]; p,q=pos[i],pos[j]
        if abs(p-q)==1: lo=min(p,q); hi=lo; i,j=o[lo],o[lo+1]; o[lo],o[lo+1]=j,i; pos[i],pos[j]=lo+1,lo
        else:                                                                                  # several pairs cross at the same point: sort again just after it
            miss+=1; t=T[e]*(1+1e-12) if e+1==len(T) else .5*(T[e]+T[e+1]); o=np.argsort(y+t*s); lo=0; hi=n-2
            for r in range(n): pos[o[r]]=r
        for r in range(lo,hi+1): Y[r+1]=Y[r]+y[o[r]]; V[r+1]=V[r]+s[o[r]]
        for k in range(lo+1,hi+2):
            v=f+Y[k]+K*np.sqrt(V[k])+phi[k]
            if v<best[k]-1e-12: best[k]=v; sets[k,:k]=o[:k]
    return best,sets,miss
def price(I,pi,keep=1):
    """exact minimum of c(S)-pi(S) over all nonempty S, and a list of (value,set): the best set of every site, or of every site and size if keep>1"""
    out=[]; a,b=np.triu_indices(I.n,1); ds=I.s[a]-I.s[b]
    for j in range(I.m):
        y=I.d[:,j]-pi
        with np.errstate(divide="ignore",invalid="ignore"): th=(y[b]-y[a])/ds
        w=np.flatnonzero(np.isfinite(th)&(th>0)); w=w[np.argsort(th[w])]; v,S,_=sweep(y,I.s,I.f[j],I.K,I.phi,a[w],b[w],th[w])
        for k in ([int(np.argmin(v))] if keep==1 else sorted({int(np.argmin(v)),*np.flatnonzero(v<-1e-7).tolist()})): out.append((float(v[k]),tuple(sorted(S[k,:k].tolist()))))
    return min(v for v,_ in out),out
def mat(cols,n): return csc_matrix((np.ones(sum(map(len,cols))),np.concatenate(cols).astype(int),np.cumsum([0]+[len(c) for c in cols])),shape=(n,len(cols)))
def lp(I,tl=60,stop=None,smooth=.7):
    """value and duals of the set-partitioning LP (solved as a covering LP: c is increasing in S); smoothed duals; stop: give up as soon as the value falls below it"""
    n=I.n; cols=[(i,) for i in range(n)]+([tuple(range(n))] if n>1 else []); S=set(cols); val=[I.c(c) for c in cols]; t=time.time(); it=0; bound=-np.inf; ref=None
    while True:
        r=linprog(val,A_ub=-mat(cols,n),b_ub=-np.ones(n),bounds=(0,None),method="highs"); pi=-r.ineqlin.marginals; it+=1
        if stop is not None and r.fun<stop-1e-6: return dict(lp=r.fun,exact=False,below=True)
        for a in ((smooth,0.) if ref is not None else (0.,)):
            q=a*ref+(1-a)*pi if a else pi; b,o=price(I,q,keep=2); lb=q.sum()+min(b,0)*n
            if lb>bound: bound=lb; ref=q
            new=0
            for v,c in sorted(((I.c(c)-pi[list(c)].sum(),c) for c in {c for _,c in o}))[:3*n]:
                if v<-1e-7 and c not in S: S.add(c); cols.append(c); val.append(I.c(c)); new+=1
            if new: break
        if not new or r.fun-bound<1e-7*abs(r.fun): return dict(lp=r.fun,exact=bool(r.fun-bound<1e-6*abs(r.fun)),pi=pi,cols=cols,val=val,rounds=it,bound=bound)
        if time.time()-t>tl: return dict(lp=r.fun,exact=False,pi=pi,cols=cols,val=val,rounds=it,bound=bound)
def stable(I,c,tl=20):
    """True: core nonempty (up to one millionth of the cost); False: a fractional split of c is strictly cheaper, so the core is empty; None: undecided"""
    if len(c)==1: return True
    v=I.c(c); r=lp(I.sub(c),tl,stop=v*(1-1e-6)); return False if r["lp"]<v*(1-1e-6)-1e-6 else True if r["bound"]>=v*(1-2e-6) else None
def milp_pool(cols,val,n,hi,tl):
    r=milp(val,constraints=LinearConstraint(mat(cols,n),1,hi),integrality=np.ones(len(cols)),bounds=Bounds(0,1),options=dict(time_limit=tl,mip_rel_gap=1e-7)); return None if r.x is None else [cols[i] for i in np.flatnonzero(r.x>.5)]
def trim(I,P):
    """cover -> partition: a firm in several groups stays only where leaving would save least; no group gets dearer"""
    P=[set(c) for c in P]
    for i in range(I.n):
        w=[c for c in P if i in c]
        if len(w)>1:
            k=min(w,key=lambda c:I.c(c)-(I.c(c-{i}) if len(c)>1 else 0))
            for c in w:
                if c is not k: c.discard(i)
        P=[c for c in P if c]
    return [tuple(sorted(c)) for c in P]
def ip(I,cols,val,bad,tl=15):
    """cheapest partition found from the pool without the groups in bad: a cover is trimmed, its groups join the pool, then the partition problem is solved"""
    n=I.n; S=set(cols); g=[i for i,c in enumerate(cols) if c not in bad]; C=milp_pool([cols[i] for i in g],[val[i] for i in g],n,n,tl); best=[(i,) for i in range(n)]
    if C is not None:
        T=trim(I,C)
        for c in T:
            if c not in S: S.add(c); cols.append(c); val.append(I.c(c))
        if not set(T)&bad: best=T
    g=[i for i,c in enumerate(cols) if c not in bad]; Q=milp_pool([cols[i] for i in g],[val[i] for i in g],n,1,tl); f=lambda P:sum(I.c(c) for c in P)
    if Q is not None and f(Q)<f(best): best=Q
    return f(best),best
def solve(I,tl=60):
    t=time.time(); r=lp(I,tl); cols,val=r["cols"],r["val"]; S=set(cols); n=I.n; tlp=time.time()-t; memo={}
    for z in(.002,.01):                                                                       # more columns near the optimum: price with slightly raised duals
        for v,c in price(I,r["pi"]*(1+z),keep=2)[1]:
            if c not in S and I.c(c)-r["pi"][list(c)].sum()<.02*r["lp"]: S.add(c); cols.append(c); val.append(I.c(c))
    def st(P):
        for c in P:
            if c not in memo: memo[c]=stable(I,c)
        return [memo[c] for c in P]
    bad=set(); obj,P=ip(I,cols,val,bad); free,s0=obj,st(P); s=s0
    while not all(x is True for x in s): bad|={c for c,x in zip(P,s) if x is not True}; obj,P=ip(I,cols,val,bad); s=st(P)
    alone=sum(I.c((i,)) for i in range(n)); return dict(groups=[list(map(int,c)) for c in P],lp=r["bound"],lp_exact=r["exact"],cheapest_found=free,cheapest_found_unstable=sum(x is False for x in s0),undecided=sum(x is None for x in s0),stable=obj,gap_pct=100*(obj-r["bound"])/obj,alone=alone,together=I.c(range(n)),sizes=sorted(map(len,P),reverse=True),rounds=r["rounds"],columns=len(cols),time_lp=tlp,time=time.time()-t)
if __name__=="__main__":
    n,seed,t,g,f=int(sys.argv[1]),int(sys.argv[2]),*map(float,sys.argv[3:6]); r=solve(Inst.random(n,seed,t,g,f)); print(n,seed,t,g,f,{k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()})
