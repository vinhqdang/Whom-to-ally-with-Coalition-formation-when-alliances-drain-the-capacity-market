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
    """one site: for every size k the best value over theta>0 and its set.  Between crossing points only two neighbours swap, so each event costs O(1); a run of tied crossings costs O(b log b) for its b firms."""
    n=len(y); o=np.argsort(s,kind="mergesort"); o=o[np.argsort(y[o],kind="mergesort")]; pos=np.empty(n,np.int64); Y=np.zeros(n+1); V=np.zeros(n+1); best=np.empty(n+1); sets=np.zeros((n+1,n),np.int64); miss=0
    for q in range(n): pos[o[q]]=q; Y[q+1]=Y[q]+y[o[q]]; V[q+1]=V[q]+s[o[q]]
    best[0]=np.inf
    for k in range(1,n+1): best[k]=f+Y[k]+K*np.sqrt(V[k])+phi[k]; sets[k,:k]=o[:k]
    stamp=np.full(n,-1,np.int64); inv=np.empty(n,np.int64); start=0
    for e in range(len(T)):
        i,j=A[e],B[e]; p,q=pos[i],pos[j]
        near=1e-12*T[e]; more=e+1<len(T) and T[e+1]-T[e]<=near; tied=more or (e>0 and T[e]-T[e-1]<=near)
        if more: continue                                                                      # several pairs cross at the same point: wait for the last of them
        if tied:                                                                               # the run start..e: only its firms change order, inside their own positions
            t=T[e]*(1+1e-12) if e+1==len(T) else .5*(T[e]+T[e+1]); b=0
            for r in range(start,e+1):
                for x in range(2):
                    w=A[r] if x==0 else B[r]
                    if stamp[w]!=e: stamp[w]=e; inv[b]=w; b+=1
            ps=np.sort(pos[inv[:b]]); fs=inv[:b][np.argsort(y[inv[:b]]+t*s[inv[:b]])]
            for r in range(b): o[ps[r]]=fs[r]; pos[fs[r]]=ps[r]
            for r in range(b):                                                                 # every block of these positions is contiguous, so the prefix sums go through them one by one
                p=ps[r]; Y[p+1]=Y[p]+y[o[p]]; V[p+1]=V[p]+s[o[p]]; k=p+1
                v=f+Y[k]+K*np.sqrt(V[k])+phi[k]
                if v<best[k]-1e-12: best[k]=v; sets[k,:k]=o[:k]
        else:
            if abs(p-q)==1: lo=min(p,q); hi=lo; i,j=o[lo],o[lo+1]; o[lo],o[lo+1]=j,i; pos[i],pos[j]=lo+1,lo
            else:                                                                              # rounding only: sort again just after the crossing
                miss+=1; t=T[e]*(1+1e-12) if e+1==len(T) else .5*(T[e]+T[e+1]); o=np.argsort(y+t*s); lo=0; hi=n-2
                for r in range(n): pos[o[r]]=r
            for r in range(lo,hi+1): Y[r+1]=Y[r]+y[o[r]]; V[r+1]=V[r]+s[o[r]]
            for k in range(lo+1,hi+2):
                v=f+Y[k]+K*np.sqrt(V[k])+phi[k]
                if v<best[k]-1e-12: best[k]=v; sets[k,:k]=o[:k]
        start=e+1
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
        if not new or r.fun-bound<1e-7*abs(r.fun): return dict(lp=r.fun,exact=bool(r.fun-bound<1e-6*abs(r.fun)),pi=pi,cols=cols,val=val,rounds=it,bound=bound,x=r.x)
        if time.time()-t>tl: return dict(lp=r.fun,exact=False,pi=pi,cols=cols,val=val,rounds=it,bound=bound)
def stable(I,c,tl=20,split=None):
    """True: core nonempty (up to one millionth of the cost); False: a fractional split of c is strictly cheaper, so the core is empty; None: undecided"""
    if len(c)==1: return True
    v=I.c(c); r=lp(I.sub(c),tl)
    if r["lp"]>=v*(1-1e-6)-1e-6: return True if r["bound"]>=v*(1-2e-6) else None
    if split is not None and "x" in r: L=list(c); split[c]=[(w,tuple(L[i] for i in q)) for w,q in zip(r["x"],r["cols"]) if w>1e-9]
    return False
def transfer(I,c,y,b):
    """y: fractional split of c that is cheaper than c.  Exchanging firms one for one gives a fractional split of b, |b|=|c|; if it is cheaper than b, the core of b is empty as well"""
    o=sorted(set(c)-set(b),key=lambda i:I.s[i]); m=dict(zip(o,sorted(set(b)-set(c),key=lambda i:I.s[i]))); v=I.c(b); z=0.
    for w,q in y:
        z+=w*I.c([m.get(i,i) for i in q])
        if z>=v*(1-2e-6)-1e-6: return False
    return True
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
def grid(I,pi):
    """for every site and size the set of least reduced cost, whatever its sign"""
    out=set(); a,b=np.triu_indices(I.n,1); ds=I.s[a]-I.s[b]
    for j in range(I.m):
        y=I.d[:,j]-pi
        with np.errstate(divide="ignore",invalid="ignore"): th=(y[b]-y[a])/ds
        w=np.flatnonzero(np.isfinite(th)&(th>0)); w=w[np.argsort(th[w])]; v,S,_=sweep(y,I.s,I.f[j],I.K,I.phi,a[w],b[w],th[w])
        for k in range(1,I.n+1): out.add(tuple(sorted(S[k,:k].tolist())))
    return out
class Pool:
    """groups that can still be part of a better partition: a partition with S costs at least base + reduced cost of S"""
    def __init__(p,I,pi,lowest): p.late=False; p.I,p.pi,p.base,p.D=I,pi,pi.sum()+(I.n-1)*min(lowest,0),{}
    def add(p,C):
        for c in C:
            if c and c not in p.D: v=p.I.c(c); p.D[c]=(v,v-p.pi[list(c)].sum())
    def best(p,bad,ub,tl,only=None):
        """cheapest partition of the pool that costs less than ub, or None"""
        eps=1e-7*abs(ub); C=[c for c,(v,q) in p.D.items() if c not in bad and p.base+q<ub-eps and (only is None or c in only)]
        if len({i for c in C for i in c})<p.I.n: return None
        r=milp([p.D[c][0] for c in C],constraints=LinearConstraint(mat(C,p.I.n),1,1),integrality=np.ones(len(C)),bounds=Bounds(0,1),options=dict(time_limit=tl,mip_rel_gap=1e-7))
        p.late|=r.status==1
        if r.x is None: return None
        P=[C[i] for i in np.flatnonzero(r.x>.5)]; return P if sum(p.D[c][0] for c in P)<ub-eps else None
    def near(p,P,ub):
        """groups close to the partition P: one firm added, removed or exchanged; two groups merged; one or two groups cut in two with one part from the pool or from pricing inside the group"""
        n=p.I.n; new=set(); every=range(n); F=[frozenset(c) for c in P]
        for c in F:
            o=[i for i in every if i not in c]; new|={tuple(sorted(c|{i})) for i in o}|{tuple(sorted(c-{i})) for i in c}|{tuple(sorted((c-{i})|{j})) for i in c for j in o}
            if len(c)>2: L=sorted(c); new|={tuple(L[i] for i in q) for q in grid(p.I.sub(L),p.pi[L])}
        p.add(c for c in new); keep=[(sum(1<<i for i in c),c) for c,(v,q) in p.D.items() if p.base+q<ub]; new=set(); U=F+[a|b for a,b in itertools.combinations(F,2)]; new|={tuple(sorted(u)) for u in U}
        for u in U:
            m=sum(1<<i for i in u); new|={tuple(sorted(u-set(c))) for k,c in keep if k&~m==0 and k!=m}
        p.add(new)
def solve(I,tl=60,search=120):
    """LP bound, then cheapest partition and cheapest stable partition found; search: seconds for the second and third part together"""
    t=time.time(); r=lp(I,tl); n=I.n; tlp=time.time()-t; pi=r["pi"]; low=price(I,pi)[0]; pool=Pool(I,pi,low); pool.add(r["cols"]); pool.add(grid(I,pi)); memo={}; split={}; f=lambda P:sum(I.c(c) for c in P); t1=time.time(); single=[(i,) for i in range(n)]
    def st(c):
        if c not in memo: memo[c]=stable(I,c,split=split)
        return memo[c]
    P0,ub=single,f(single)*(1+1e-6); C=milp_pool(r["cols"],r["val"],n,n,15)
    if C is not None and f(trim(I,C))<ub: P0=trim(I,C); ub=f(P0); pool.add(P0)
    seen=set(); tried=set(); cut=False
    def improve(P,ub,bad,check,end):
        """repeat: add groups near the best partition, solve again; with check, partitions with a group whose core is empty only extend the list bad"""
        nonlocal cut; best=P; pool.near(P,ub)
        while True:
            if time.time()>end: cut=True; break
            if check:
                for b,(v,q) in pool.D.items():
                    if b not in memo and b not in tried and pool.base+q<ub:
                        tried.add(b)
                        for c in list(split)[::-1]:
                            if len(c)==len(b) and len(set(c)-set(b))<=2 and transfer(I,c,split[c],b): memo[b]=False; bad.add(b); break
            Q=pool.best(bad,ub,15)
            if Q is None: break
            if check:
                w=[c for c in Q if st(c) is not True]
                if w:
                    bad|=set(w)
                    for c in w:
                        if c in split:
                            for b,(v,q) in pool.D.items():
                                if len(b)==len(c) and b not in memo and pool.base+q<ub and transfer(I,c,split[c],b): memo[b]=False; bad.add(b)
                    if tuple(sorted(Q)) not in seen: seen.add(tuple(sorted(Q))); pool.near(Q,ub)
                    ok={c for c in pool.D if len(c)==1 or memo.get(c) is True}; R=pool.best(bad,ub,15,ok)
                    if R is None: continue
                    Q=R
            best,ub=Q,f(Q); pool.near(Q,ub)
        return best,ub
    P0,free=improve(P0,ub,set(),False,t1+search/2); s0=[st(c) for c in P0]
    if all(x is True for x in s0): P,obj=P0,free
    else:
        S=[c for c in P0 if st(c) is True]                                                     # start: every group without a core is split by the same procedure
        for c in P0:
            if st(c) is True: continue
            if len(P0)==1: S=single; break
            S+=[tuple(c[i] for i in q) for q in solve(I.sub(c),tl,search/8)["groups"]]
        for c in S: st(c)
        seen.add(tuple(sorted(P0))); pool.near(P0,f(S)); P,obj=improve(S,f(S),{c for c in P0 if st(c) is not True},True,t1+search)
        if obj<free: P0,free,s0=P,obj,[True]
    alone=f(single); return dict(groups=[list(map(int,c)) for c in P],lp=r["bound"],lp_exact=r["exact"],cheapest_found=free,cheapest_found_unstable=sum(x is False for x in s0),undecided=sum(x is None for x in s0),stable=obj,gap_pct=100*(obj-r["bound"])/obj,alone=alone,together=I.c(range(n)),sizes=sorted(map(len,P),reverse=True),rounds=r["rounds"],columns=len(pool.D),search_cut=bool(cut or pool.late),time_lp=tlp,time=time.time()-t)
if __name__=="__main__":
    n,seed,t,g,f=int(sys.argv[1]),int(sys.argv[2]),*map(float,sys.argv[3:6]); r=solve(Inst.random(n,seed,t,g,f)); print(n,seed,t,g,f,{k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()})
