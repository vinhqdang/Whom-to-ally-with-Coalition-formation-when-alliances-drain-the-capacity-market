"""Costly links, no limit on the number of partners: independent checks (values from the definition, exact shipping LPs).
Position core: stock stays where it is.  Ownership core: a coalition may also re-place its own stock before demand."""
import itertools, sys
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from concurrent.futures import ProcessPoolExecutor
EPS=1e-7
def ship(sur,sho,E):
    """largest amount shipped directly over links E (bipartite flow, by minimum cut)"""
    P=[i for i in range(len(sur)) if sur[i]>0]; best=np.inf
    for r in range(len(P)+1):
        for X in itertools.combinations(P,r):
            nb={j for i in X for j in range(len(sho)) if (i,j) in E or (j,i) in E}
            best=min(best,sum(sur[i] for i in P if i not in X)+sum(sho[j] for j in nb))
    return best
def subsets(n): return [S for r in range(1,n+1) for S in itertools.combinations(range(n),r)]
def value(D,J,S,f):
    """best expected net gain of S over all link sets inside S"""
    P=list(itertools.combinations(S,2)); b=0.
    for r in range(1,len(P)+1):
        for E in itertools.combinations(P,r):
            g=0.
            for d in D:
                x=[J[i]-d[i] if i in S else 0 for i in range(len(J))]
                g+=ship([max(q,0) for q in x],[max(-q,0) for q in x],set(E))
            b=max(b,g/len(D)-f*r)
    return b
def core_gap(v,n):
    """least total payoff that satisfies every coalition, minus v(N); zero iff the core is nonempty"""
    Ss=subsets(n); r=linprog(np.ones(n),A_ub=[[-(i in S) for i in range(n)] for S in Ss],b_ub=[-v[S] for S in Ss],bounds=[(None,None)]*n)
    return r.fun-v[tuple(range(n))]
def gap(D,J,f):
    n=len(J); return core_gap({S:value(D,J,S,f) for S in subsets(n)},n)
def sym(n): return [[9 if i==s else 11 for i in range(n)] for s in range(n)]

# ---- least shift for n symmetric plants: MILP with lazily added coalitions
def star_forest_graphs(n,m): return [E for r in range(1,m+1) for E in itertools.combinations(list(itertools.combinations(range(n),2)),r)]
def gross(a,E,n,inside=None):
    nb=[[] for _ in range(n)]
    for i,j in E: nb[i].append(j); nb[j].append(i)
    return sum(min(1+a[i],sum(1-a[j] for j in nb[i])) for i in range(n) if nb[i])/n
def canon(E,n):
    return min(tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in E)) for p in itertools.permutations(range(n)))
def least_shift(n,f,T0=None):
    G=star_forest_graphs(n,n); reps=sorted({canon(E,n) for E in G}); best=(np.inf,None,None)
    a0=np.zeros(n); V0=max(gross(a0,E,n)-f*len(E) for E in G)
    for T in (reps if T0 is None else [T0]):
        cuts=[((i,j),) for i,j in itertools.combinations(range(n),2)]
        while True:
            # variables: a, p, u, g (gains of T), then (w,z) for every node of every cut
            nw=sum(len({x for e in E for x in e}) for E in cuts); nv=4*n+2*nw
            A=[];lo=[];hi=[]
            def add(c,l,h):
                r=np.zeros(nv)
                for k,q in c: r[k]+=q
                A.append(r);lo.append(l);hi.append(h)
            add([(i,1) for i in range(n)],0,0)
            nb={i:[j for e in T for j in e if i in e and j!=i] for i in range(n)}
            for i in range(n):
                add([(n+i,1),(i,-1)],0,np.inf);add([(n+i,1),(i,1)],0,np.inf)
                add([(3*n+i,1),(i,-1)],-np.inf,1);add([(3*n+i,1)]+[(j,1) for j in nb[i]],-np.inf,len(nb[i]))
            add([(2*n+i,1) for i in range(n)]+[(3*n+i,-1/n) for i in range(n)],-np.inf,-f*len(T))
            add([(2*n+i,1) for i in range(n)],V0-1e-9,np.inf)      # the joint gain must not fall
            k=4*n
            for E in cuts:
                K=sorted({x for e in E for x in e}); W=[]
                for i in K:
                    N=[j for e in E for j in e if i in e and j!=i]; w,z=k,k+1; k+=2; W.append(w)
                    add([(w,1),(i,-1),(z,2)],1,np.inf); add([(w,1),(z,-2*len(N))]+[(j,1) for j in N],-len(N),np.inf)
                add([(2*n+i,1) for i in K]+[(w,-1/n) for w in W],-f*len(E),np.inf)
            integ=np.zeros(nv); integ[4*n+1::2]=1
            lb=np.r_[-np.ones(n),np.zeros(3*n),np.zeros(2*nw)]; ub=np.r_[np.ones(n),np.ones(n),np.full(2*n,9.),np.tile([99.,1.],nw)]
            c=np.zeros(nv); c[n:2*n]=.5
            r=milp(c,constraints=LinearConstraint(np.array(A),lo,hi),integrality=integ,bounds=Bounds(lb,ub),options=dict(time_limit=12,mip_rel_gap=1e-7))
            if r.status==1: return (-1.,None,T)      # time limit: undecided
            if r.x is None or r.fun>=best[0]-1e-7: break
            a,u=r.x[:n],r.x[2*n:3*n]
            viol=[(gross(a,E,n)-f*len(E)-sum(u[i] for i in {x for e in E for x in e}),E) for E in G if E not in cuts]
            viol=[x for x in viol if x[0]>1e-6]
            if not viol: best=(r.fun,a,T); break
            cuts+= [E for _,E in sorted(viol,reverse=True)[:3]]
    return best
def shift_job(q): return q[:2],least_shift(*q)

# ---- three unequal plants: can stock be placed efficiently AND give a stable position?
def tri(seed):
    r=np.random.default_rng(seed); out=[]
    for _ in range(25):
        D=r.integers(0,6,(4,3)).tolist(); T=int(r.integers(4,10)); f=float(r.choice([.125,.25,.5]))
        alone=lambda J:sum(max(d[i]-J[i],0) for d in D for i in range(3))/4
        P=[(a,b,T-a-b) for a in range(T+1) for b in range(T-a+1)]
        val={J:{S:value(D,J,S,f) for S in subsets(3)} for J in P}; cost={J:alone(J)-val[J][(0,1,2)] for J in P}; m=min(cost.values())
        # best cost of a coalition holding t units, when it may re-place them
        ch={}
        for J in P:
            for S in subsets(3):
                k=(S,sum(J[i] for i in S)); ch[k]=min(ch.get(k,np.inf),sum(max(d[i]-J[i],0) for d in D for i in S)/4-val[J][S])
        own={J:core_gap({S:-ch[S,sum(J[i] for i in S)] for S in subsets(3)},3) for J in P}
        eff=[J for J in P if cost[J]<m+EPS]; pos={J:core_gap(val[J],3) for J in P}
        stab=[J for J in P if pos[J]<EPS]
        out.append(dict(eff_stable=any(pos[J]<EPS for J in eff),eff_unstable=any(pos[J]>EPS for J in eff),
            price=min(cost[J] for J in stab)-m,cost=m,own_all=all(own[J]>EPS for J in P),own_unst=sum(g>EPS for g in own.values())/len(P),
            corner=max(own[J] for J in P if max(J)==T),ex=(D,T,f)))
    return out
def basic():
    D=sym(3); e=[(f,gap(D,[10]*3,f),gap(D,[9,11,10],f)) for f in np.linspace(0,.8,33)]
    print("C1 empty at (10,10,10) exactly for 0<f<2/3:",all((g>EPS)==(1e-9<f<2/3-1e-9) for f,g,_ in e))
    print("C2 nonempty at (9,11,10) for all f:",all(h<EPS for *_,h in e),"| joint gain unchanged:",all(abs(value(D,[10]*3,(0,1,2),f)-value(D,[9,11,10],(0,1,2),f))<1e-9 for f,*_ in e))
    r=np.random.default_rng(1); ok=True
    for _ in range(400):
        f=r.uniform(0,.7); x=r.uniform(-1,1,3); x-=x.mean(); x*=r.uniform(0,1)/max(1,abs(x).max()); m=abs(x).sum()/2
        th=min(1.5*f,max(1-1.5*f,0)); 
        if abs(m-th)>1e-4 and f>1e-3: ok&=(gap(D,list(10+x),f)<EPS)<=(m>=th) 
    print("C3 no shift in ANY direction smaller than x* works (400 random shifts):",ok)
    print("   shift A->B by x* works:",all(gap(D,[10-min(1.5*f,1-1.5*f),10+min(1.5*f,1-1.5*f),10],f)<EPS for f in np.linspace(.01,.66,30)))
    for n in(3,4,5):
        fs=np.linspace(.01,2/n*1.1,9); g=[gap(sym(n),[10]*n,f) for f in fs]
        print("C4 n=%d"%n,"max |gap-formula| %.1e"%max(abs(a-(min(f/2,1/n-f/2) if n%2 and f<2/n else 0)) for a,f in zip(g,fs)))
def shifts(n,xs):
    reps=sorted({canon(E,n) for E in star_forest_graphs(n,n)},key=len)
    with ProcessPoolExecutor(2) as ex: B=list(ex.map(shift_job,[(n,x/n,T) for x in xs for T in reps]))
    for x in xs:
        R=[y for q,y in B if q[1]==x/n]; m,a,T=min((y for y in R if y[0]>=0 and y[1] is not None),default=(np.inf,None,None),key=lambda y:y[0])
        print("least shift n=%d f=%.2f/n: %.4f"%(n,x,m),"a=",None if a is None else np.round(a,3),"links",T,"undecided link sets",sum(y[0]<0 for y in R),flush=True)
def unequal():
    with ProcessPoolExecutor(2) as ex: o=[y for z in ex.map(tri,range(8)) for y in z]
    k=len(o); pr=np.array([x["price"] for x in o])
    print("three unequal plants, %d instances: some efficient position stable %.3f; some efficient position unstable %.3f"%(k,np.mean([x["eff_stable"] for x in o]),np.mean([x["eff_unstable"] for x in o])))
    print("  extra cost of the best stable position: max %.3f, cases >0: %d"%(pr.max(),(pr>EPS).sum()),"first",next((x["ex"] for x in o if x["price"]>EPS),None))
    print("  ownership core: instances with no stable split of ownership %d; mean share of unstable splits %.3f; worst gap when one plant owns all %.1e"%(sum(x["own_all"] for x in o),np.mean([x["own_unst"] for x in o]),max(x["corner"] for x in o)))
if __name__=="__main__":
    {"basic":basic,"three":lambda:shifts(3,[.2,.6,1.,1.4,1.8]),"five":lambda:shifts(5,[float(x) for x in sys.argv[2:]]),"unequal":unequal}[sys.argv[1]]()
