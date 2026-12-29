"""Three plants, costly links AND a shipping cost s_ij per unit (a missing unit costs 1).  The supplier splits T whole units; stock then stays.
How often is NO cheapest split stable, and what does stability cost?
Reading fixed before the first run: "common" means at least 10% of the cases of a natural family; below that the conflict counts as rare."""
import sys, itertools
import numpy as np
from concurrent.futures import ProcessPoolExecutor
P=((0,1),(0,2),(1,2)); SETS=[E for r in (1,2,3) for E in itertools.combinations(range(3),r)]; EPS=1e-9
def splits(T): return np.array([(a,b,T-a-b) for a in range(T+1) for b in range(T+1-a)])
def gains(D,J,s):
    """expected net shipping gain, one column per link set.  Among three plants one side (spare or short) is a single plant, so greedy by margin is optimal."""
    x=(J[:,None,:]-D[None]).astype(float); out=[]
    order=sorted(range(3),key=lambda e:s[e])
    for E in SETS:
        y=x.copy(); g=np.zeros(y.shape[:2])
        for e in order:
            if e not in E or s[e]>=1: continue
            i,j=P[e]; q=np.where((y[...,i]>0)&(y[...,j]<0),np.minimum(y[...,i],-y[...,j]),0)-np.where((y[...,i]<0)&(y[...,j]>0),np.minimum(-y[...,i],y[...,j]),0)
            y[...,i]-=q; y[...,j]+=q; g+=(1-s[e])*abs(q)
        out.append(g.mean(1))
    return np.array(out).T,np.maximum(-x,0).mean(1).sum(1)
def analyse(G,alone,f):
    n=np.array([len(E) for E in SETS]); V=np.maximum((G-f*n).max(1),0); c=alone-V; gap=np.maximum(G[:,:3]-f,0).sum(1)/2-V
    m=c.min(); best=c<m+EPS; st=gap<=EPS
    return m,best,st,c[st].min(),(G-f*n).max(1),gap
def demand(r,kind,q):
    if kind=="identical":                       # every scenario in all six orders: exactly exchangeable plants
        d=np.maximum(np.rint(r.normal(10,r.uniform(2,6),(max(q//6,1),3))),0); return np.vstack([d[:,p] for p in itertools.permutations(range(3))]).astype(int)
    m=np.full(3,10.) if kind=="similar" else r.uniform(4,16,3); return np.maximum(np.rint(m*(1+r.uniform(.2,.6)*r.normal(size=(q,3)))),0).astype(int)
def shipping(r,mode,lev):
    if mode=="same": return np.full(3,lev)
    z=r.uniform(size=(3,2)); d=np.array([np.hypot(*(z[i]-z[j])) for i,j in P]); return lev*d/d.mean()    # by distance, mean lev
def job(a):
    kind,mode,lev,seed,n=a; r=np.random.default_rng([["identical","similar","different"].index(kind),mode=="same",int(100*lev),seed]); o=[]
    for _ in range(n):
        D=demand(r,kind,30); T=int(round(D.sum(1).mean()*r.choice([.8,1.,1.2]))); s=shipping(r,mode,lev); J=splits(T); G,al=gains(D,J,s)
        ref=np.abs(J-D.mean(0)*T/D.sum(1).mean()).sum(1).argmin()     # split closest to mean demand
        v=G[ref,:3].max()
        if v<=EPS: continue
        for q in (.2,.4,.6,.8):
            m,best,st,cs,net,gap=analyse(G,al,q*v); o.append((q,not st[best].any(),cs/m-1,net[best].max()>EPS,not st[ref],(~st).mean()))
    return a[:3],np.array(o,float)
def check():
    from scipy.optimize import linprog
    from link_costs import core_gap, subsets
    r=np.random.default_rng(5); bad=n=0
    for _ in range(25):
        D=r.integers(0,9,(4,3)); s=r.uniform(0,1.2,3); T=10; J=splits(T); G,al=gains(D,J,s); k=int(r.integers(len(J))); f=r.uniform(0,.6)
        for e,E in enumerate(SETS):
            tot=0
            for d in D:
                x=J[k]-d; var=[(i,j,1-s[l]) for l in E for i,j in (P[l],P[l][::-1])]
                A=[[(i==h)*1. for i,j,_ in var] for h in range(3)]+[[(j==h)*1. for i,j,_ in var] for h in range(3)]
                tot-=linprog([-w for *_,w in var],A_ub=A,b_ub=[max(q,0) for q in x]+[max(-q,0) for q in x]).fun
            n+=1; bad+=abs(tot/4-G[k,e])>1e-7
        m,best,st,cs,net,gap=analyse(G,al,f); v={S:0. for S in subsets(3)}
        for l,p in enumerate(P): v[p]=max(0,G[k,l]-f)
        v[0,1,2]=max(0,net[k]); n+=1; bad+=(core_gap(v,3)>1e-8)!=(gap[k]>1e-8)
    print("checks against LP: %d, mismatches %d"%(n,bad))
def robust(a):
    """same seeds, but q scenarios and every unit cut into z parts"""
    kind,lev,q,z,seed,n=a; r=np.random.default_rng([7,seed]); o=[]
    for _ in range(n):
        D=demand(r,kind,q)*z; T=int(round(D.sum(1).mean()*r.choice([.8,1.,1.2]))); J=splits(T); s=np.full(3,lev); G,al=gains(D,J,s)
        ref=np.abs(J-T/3).sum(1).argmin(); v=G[ref,:3].max()
        if v<=EPS: continue
        for h in (.2,.4,.6,.8):
            m,best,st,cs,net,gap=analyse(G,al,h*v); o.append((not st[best].any(),cs/m-1))
    return a[:4],np.array(o,float)
if __name__=="__main__":
    if sys.argv[1]=="robust":
        K=[("identical",.5,30,1),("identical",.5,30,2),("identical",.5,30,3),("identical",.5,120,1),("similar",.5,30,1),("similar",.5,120,1),("similar",.5,480,1)]
        N={1:40,2:20,3:12}
        with ProcessPoolExecutor(4) as ex: R=list(ex.map(robust,[(*c,s,N[c[3]]//(2 if c[2]>120 else 1)) for c in K for s in range(4)]))
        for c in K:
            x=np.vstack([y[1] for y in R if y[0]==c]); b=x[:,0]>0
            print(f"{c[0]} shipping {c[1]}, {c[2]} scenarios, unit cut in {c[3]}: {len(x)//4} instances, conflict {100*b.mean():.1f}%, extra cost then mean {100*x[b,1].mean() if b.any() else 0:.2f}%")
        sys.exit()
    check(); K=[(k,m,l) for k in("identical","similar","different") for m in("same","distance") for l in(0.,.1,.3,.5,.7) if not(m=="distance" and l==0)]
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(job,[(*c,s,int(sys.argv[1])) for c in K for s in range(2)]))
    print("plants     shipping   level cases | conflict % at f=.2 .4 .6 .8 of best pair gain | all | extra cost % when conflict (mean,max) | mean-demand split unstable % | links used in a cheapest plan %")
    for c in K:
        x=np.vstack([y[1] for y in R if y[0]==c]); b=x[:,1]>0; w=lambda z,g:g(z) if len(z) else 0
        print(f"{c[0]:10s} {c[1]:9s} {c[2]:4.1f} {len(x):6d} | "+" ".join(f"{100*x[x[:,0]==q,1].mean():5.1f}" for q in(.2,.4,.6,.8))+f" | {100*b.mean():5.1f} | {100*w(x[b,2],np.mean):5.2f} {100*w(x[b,2],np.max):5.2f} | {100*x[:,4].mean():5.1f} | {100*x[:,3].mean():5.1f}")
