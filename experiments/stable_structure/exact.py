"""exact price of stability by dynamic programming over all subsets, 14 firms, and comparison with the column-generation procedure
exact.py PART PARTS SECONDS OUT ; resumable, run again until 'complete'
The cheapest partition without forbidden groups is computed exactly; its groups are tested for a nonempty core by a linear program with constraint generation over all subsets;
groups with an empty core are forbidden and the step is repeated.  The first partition whose groups are all stable is a cheapest stable one."""
import sys, os, json, time
from inventory import *
@njit(cache=False)
def costs(n,d,f,s,K,phi):
    m=d.shape[1]; N=1<<n; c=np.full(N,np.inf); v=np.zeros(N); z=np.zeros(N,np.int64)
    for M in range(1,N):
        b=0
        while not (M>>b)&1: b+=1
        v[M]=v[M&(M-1)]+s[b]; z[M]=z[M&(M-1)]+1
    w=np.zeros(N)
    for j in range(m):
        for M in range(1,N):
            b=0
            while not (M>>b)&1: b+=1
            w[M]=w[M&(M-1)]+d[b,j]; c[M]=min(c[M],f[j]+w[M])
    for M in range(1,N): c[M]+=K*np.sqrt(v[M])+phi[z[M]]
    return c
@njit(cache=False)
def dp(n,c):
    N=1<<n; F=np.zeros(N); A=np.zeros(N,np.int64)
    for M in range(1,N):
        low=M&-M; R=M^low; s=R; b=np.inf; a=0
        while True:
            q=c[s|low]+F[R^s]
            if q<b: b=q; a=s|low
            if s==0: break
            s=(s-1)&R
        F[M]=b; A[M]=a
    return F,A
def parts(A,n):
    M=(1<<n)-1; P=[]
    while M: P.append(int(A[M])); M^=int(A[M])
    return P
def core(c,F,S,n):
    """is the core of S nonempty?  F: cheapest partition value of every subset"""
    v=c[S]; e=1e-7*v
    if F[S]<v-e: return False
    m=[i for i in range(n) if S>>i&1]; k=len(m)
    if k==1: return True
    B=((np.arange(1,1<<k)[:,None]>>np.arange(k))&1).astype(float); C=c[(B.astype(np.int64)*(1<<np.array(m))).sum(1)]; use=np.zeros(len(C),bool); use[[(1<<i)-1 for i in range(k)]]=True; use[-1]=True
    while True:
        r=linprog(-np.ones(k),A_ub=B[use],b_ub=C[use],bounds=(0,None),method="highs")
        if -r.fun<v-e: return False
        g=B@r.x-C; w=np.argsort(-g)[:20]; w=w[g[w]>e/10]
        if not len(w): return True
        use[w]=True
def exact(I):
    n=I.n; c=costs(n,I.d,I.f,I.s,I.K,I.phi); F0,A=dp(n,c); P=parts(A,n); memo={}; D=c.copy(); it=0; z=lambda P:sorted((bin(p).count("1") for p in P),reverse=True); s0=z(P); first=None; F=F0
    while True:
        it+=1; bad=[]
        for S in P:
            if S not in memo: memo[S]=core(c,F0,S,n)
            if not memo[S]: bad.append(S)
        if first is None: first=len(bad)
        if not bad: return dict(cheapest=float(F0[-1]),unstable_groups=first,stable=float(F[-1]),sizes_cheapest=s0,sizes_stable=z(P),steps=it)
        D[bad]=np.inf; F,A=dp(n,D); P=parts(A,n)
if __name__=="__main__":
    part,parts_,T,out=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4]; out=f"{out}.{part}"; t0=time.time(); done=set()
    if os.path.exists(out): done={tuple(json.loads(l)["key"]) for l in open(out)}
    K=[(14,seed,t,g,f) for seed in range(200,210) for t in(10.,50.,200.) for g in(.5,2.,8.,32.) for f in(0.,100.,400.)]
    for key in K[part::parts_]:
        if key in done: continue
        if time.time()-t0>T: sys.exit("time up, run again to continue")
        I=Inst.random(*key); a=time.time(); r=exact(I); r["time"]=time.time()-a; x=solve(I); r["cg_lp"]=float(x["lp"]); r["cg_cheapest"]=float(x["cheapest_found"]); r["cg_stable"]=float(x["stable"]); open(out,"a").write(json.dumps(dict(key=key,**r))+"\n")
    print("complete")
