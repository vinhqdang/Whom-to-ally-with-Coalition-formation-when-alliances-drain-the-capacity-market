"""Three plants: exact range of link costs with an empty core, L<f<U; how often it is non-empty; and the ownership core of the symmetric example."""
import sys, itertools
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from link_costs import gap, value, subsets, core_gap, sym
def gross(D,J,E):
    """expected amount shipped over links E, three plants (vectorised, direct shipping)"""
    x=J-D; s=np.maximum(x,0); h=np.maximum(-x,0)
    best=np.full(len(D),np.inf)
    for r in range(4):
        for X in itertools.combinations(range(3),r):
            nb={j for i in X for j in range(3) if (min(i,j),max(i,j)) in E and i!=j}
            best=np.minimum(best,s[:,[i for i in range(3) if i not in X]].sum(1)+h[:,sorted(nb)].sum(1))
    return best.mean()
P=[(0,1),(0,2),(1,2)]
def LU(D,J):
    v=sorted((gross(D,J,[e]) for e in P),reverse=True); p=sum(v)
    G2=max(gross(D,J,[a,b]) for a,b in itertools.combinations(P,2)); G3=gross(D,J,P)
    return max(2*G2-p,(2*G3-p)/3),v[1]+v[2]-v[0]
def draw(r,kind):
    if kind=="cyclic":       # one plant has a surplus, the others lack goods: the pattern of the example, with noise
        D=np.array(sym(3))+r.integers(-1,2,(3,3)); return D,np.full(3,10)
    if kind=="narrow": return r.integers(5,16,(5,3)),np.full(3,10)
    if kind=="many": return r.integers(0,21,(60,3)),np.full(3,10)
    return r.integers(0,21,(5,3)),(np.full(3,10) if kind=="wide" else r.integers(3,18,3))
def job(a):
    kind,seed,n=a; r=np.random.default_rng(seed); z=np.array([LU(*draw(r,kind)) for _ in range(n)]); return kind,z
if __name__=="__main__":
    r=np.random.default_rng(3); bad=n=0
    for _ in range(250):
        D,J=draw(r,["cyclic","wide"][_%2]); l,u=LU(D,J)
        for f in ([l+(u-l)*.5,l+(u-l)*.05,u-(u-l)*.05,l*.9,u*1.1] if u>l+1e-9 else r.uniform(0,max(u,.5),2)):
            if f<=1e-6: continue
            g=gap(D.tolist(),J.tolist(),f); n+=1; bad+=(g>1e-7)!=(l+1e-9<f<u-1e-9)
    print("range formula against the LP: %d checks, %d mismatches"%(n,bad))
    with ProcessPoolExecutor(3) as ex: R=list(ex.map(job,[(k,10*q+s,1500) for q,k in enumerate(("cyclic","narrow","wide","many","random stock")) for s in range(3)]))
    for k in dict.fromkeys(x[0] for x in R):
        z=np.vstack([x[1] for x in R if x[0]==k]); one=z[:,1]>1e-9; w=np.maximum(z[:,1]-z[:,0],0)
        print(f"{k:13s} one partner only, unstable at f=0: {one.mean():.3f} | no limit, unstable at some f: {(w>1e-9).mean():.4f} | share of the unstable range [0,U) that survives: {(w[one]/z[one,1]).mean():.3f}")
    # ownership core of the symmetric example: a coalition may re-place its own stock before demand (integer grid)
    D=sym(3); ok1=ok2=True
    grid=[J for J in itertools.product(range(7,14),repeat=3)]
    for f in (.05,.2,1/3,.45,.6):
        ch={}
        for S in subsets(3):
            for J in grid:
                if any(J[i]!=10 for i in range(3) if i not in S): continue
                t=sum(J[i] for i in S)
                if (len(S)==3 and t!=30) or (len(S)==2 and t not in(19,20,21)): continue
                c=sum(max(d[i]-J[i],0) for d in D for i in S)/3-value(D,J,S,f); ch[S,t]=min(ch.get((S,t),9),c)
        g=lambda J:core_gap({S:-ch[S,sum(J[i] for i in S)] for S in subsets(3)},3)
        ok1&=g((10,10,10))>1e-7; ok2&=g((9,11,10))<1e-7
    print("coalitions may re-place their own stock: owning (10,10,10) unstable:",ok1,"| owning (9,11,10) stable:",ok2)
