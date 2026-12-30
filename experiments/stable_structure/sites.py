"""set D: as set A, but the site costs differ: f_j uniform on [0,2f]; exact price of stability, 14 firms.  Also margins of the stability tests in sets A and D.
sites.py run PART PARTS OUT   |   sites.py margins PART PARTS OUT"""
import sys, json
from exact import *
def inst(kind,key):
    I=Inst.random(*key)
    if kind=="D": I.f=np.random.default_rng([key[1],77]).uniform(0,2*key[4],I.m)
    return I
D=[(14,seed,t,g,f) for seed in range(300,310) for t in(10.,50.,200.) for g in(.5,2.,8.,32.) for f in(100.,400.)]
A=[(14,seed,t,g,f) for seed in range(200,210) for t in(10.,50.,200.) for g in(.5,2.,8.,32.) for f in(0.,100.,400.)]
def margin(c,S,n):
    """(largest x(S) with x(T)<=c(T) for all proper subsets T, minus c(S)) / c(S): negative iff the core of S is empty"""
    m=[i for i in range(n) if S>>i&1]; k=len(m); B=((np.arange(1,(1<<k)-1)[:,None]>>np.arange(k))&1).astype(float); C=c[(B.astype(np.int64)*(1<<np.array(m))).sum(1)]; use=np.zeros(len(C),bool); use[[(1<<i)-1 for i in range(k)]]=True; use[[(1<<k)-1-(1<<i)-1 for i in range(k)]]=True
    while True:
        r=linprog(-np.ones(k),A_ub=B[use],b_ub=C[use]/c[S],bounds=(None,None),method="highs",options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10)); assert r.status==0; g=B@r.x-C/c[S]; w=np.argsort(-g)[:20]; w=w[(g[w]>1e-10)&~use[w]]
        if not len(w): return -r.fun-1
        use[w]=True
def margins(I):
    """margins of all groups that the exact method tests"""
    n=I.n; c=costs(n,I.d,I.f,I.s,I.K,I.phi); M={}; Dc=c.copy()
    while True:
        F,A_=dp(n,Dc); P=parts(A_,n); bad=[]
        for S in P:
            if bin(S).count("1")>1 and S not in M: M[S]=margin(c,S,n)
            if M.get(S,0)<-1e-9: bad.append(S)
        if not bad: return list(M.values())
        Dc[bad]=np.inf
if __name__=="__main__":
    what,part,ps,out=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]; fo=open(f"{out}.{part}","w")
    for kind,key in ([("D",k) for k in D] if what=="run" else [("A",k) for k in A]+[("D",k) for k in D])[part::ps]:
        I=inst(kind,key)
        if what=="run": r=exact(I); x=solve(I); r.update(cg_lp=float(x["lp"]),cg_cheapest=float(x["cheapest_found"]),cg_stable=float(x["stable"]))
        else: r=dict(set=kind,margins=margins(I))
        fo.write(json.dumps(dict(key=key,**r))+"\n")
    print("complete")
