"""Optimal stable coalition structure of a cooperative knapsack game by column generation.
Fact used: an optimal solution of the set-partitioning LP gives weight only to coalitions with a nonempty core, so its value bounds the best stable structure
as well as the best structure, and no stability constraint is needed in pricing.  If the LP optimum equals an integer solution, its dual prices are payoffs that no coalition,
inside or across the groups, can improve upon."""
import sys, time, json, itertools
import numpy as np, highspy
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from numba import njit
@njit(cache=False)
def dp(z,p,av,a,b,al):
    """coalition value: z 0-1 members"""
    n,m=p.shape; B=0.
    for i in range(n):
        if z[i]: B+=b[i]
    C=int(np.floor(B+1e-9)); f=np.zeros(C+1); g=np.empty(n)
    for j in range(m):
        k=0
        for i in range(n):
            if z[i] and av[i,j]: g[k]=p[i,j]; k+=1
        if k==0: continue
        cap=1 if k==1 else int(np.floor(al*k+1e-9)); h=np.sort(g[:k])[::-1]; w=a[j]
        for u in range(cap):
            for c in range(C,w-1,-1):
                x=f[c-w]+h[u]
                if x>f[c]: f[c]=x
    return f[C]
@njit(cache=False)
def search(z,pi,p,av,a,b,al):
    """best-improvement search on V(c)-pi(c): add, drop, swap"""
    n=len(z); best=dp(z,p,av,a,b,al)-(pi*z).sum()
    while True:
        bi=-1; bk=-1; bb=best+1e-7
        for i in range(n):
            z[i]^=1
            if z.sum()>0:
                v=dp(z,p,av,a,b,al)-(pi*z).sum()
                if v>bb: bb=v; bi=i; bk=-1
            z[i]^=1
        if bi<0:
            for i in range(n):
                if z[i]:
                    for k in range(n):
                        if not z[k]:
                            z[i]=0; z[k]=1; v=dp(z,p,av,a,b,al)-(pi*z).sum()
                            if v>bb: bb=v; bi=i; bk=k
                            z[i]=1; z[k]=0
        if bi<0: return best
        z[bi]^=1
        if bk>=0: z[bk]^=1
        best=bb
class Game:
    """n players, items with weight a_j (integer), profit p_ij, availability; budgets b_i; common items capped at alpha times the number of members having access"""
    def __init__(S,a,p,av,b,alpha): S.a,S.p,S.av,S.b,S.al=np.array(a),np.array(p,float),np.array(av,bool),np.array(b,float),alpha; S.n,S.m=S.p.shape; S.memo={}; S.evals=0
    @staticmethod
    def random(n,alpha,seed,m=50,q=.5,rho=.3):
        r=np.random.default_rng(seed); av=r.random((n,m))<q; p=r.integers(10,101,(n,m)); a=r.integers(5,11,m); return Game(a,p,av,rho*(av*a).sum(1),alpha)
    def v(S,c):
        c=tuple(sorted(c))
        if c in S.memo: return S.memo[c]
        S.evals+=1; z=np.zeros(S.n,np.int64); z[list(c)]=1; S.memo[c]=dp(z,S.p,S.av,S.a,S.b,S.al); return S.memo[c]
    def core(S,c):
        """payoffs in the core of the game restricted to c, or None (row generation over all subsets by size)"""
        c=tuple(sorted(c)); k=len(c)
        if k<=2:
            if k==1: return {c[0]:S.v(c)}
            x,y=S.v(c[:1]),S.v(c[1:]); s=S.v(c)-x-y; return {c[0]:x+s/2,c[1]:y+s/2} if s>=-1e-9 else None
        T=[t for z in range(1,k) for t in itertools.combinations(c,z)]; A=np.array([[-1. if i in t else 0. for i in c] for t in T]); r=linprog(np.ones(k),A_ub=A,b_ub=[-S.v(t) for t in T],bounds=(None,None))
        if r.fun>S.v(c)+1e-7: return None
        x=r.x+(S.v(c)-r.fun)/k; return dict(zip(c,x))
def price(G,pi,minsize=1,tl=60,known=()):
    """max V(c)-pi(c) over |c|>=minsize as one MIP; returns (best coalition, value, upper bound)"""
    n,m=G.n,G.m; h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("time_limit",float(tl)); h.setOptionValue("mip_rel_gap",0.); h.setOptionValue("mip_abs_gap",1e-4)
    z=[h.addBinary(obj=-pi[i]) for i in range(n)]; load=[]
    for j in range(m):
        I=[i for i in range(n) if G.av[i,j]]
        if not I: continue
        x=[h.addVariable(0,1,G.p[i,j]) for i in I]
        for i,xx in zip(I,x): h.addConstr(xx<=z[i])
        if G.al<1:
            y=h.addVariable(0,len(I)); h.changeColIntegrality(y.index,highspy.HighsVarType.kInteger); w=h.addBinary(); cnt=sum(z[i] for i in I); h.addConstr(sum(x)==y)
            h.addConstr(y<=G.al*cnt+(1-G.al)*(1-w)); h.addConstr(cnt<=1+(len(I)-1)*w)
        else:
            y=h.addVariable(0,len(I)); h.changeColIntegrality(y.index,highspy.HighsVarType.kInteger); h.addConstr(sum(x)==y)
        load.append((G.a[j],y))
    h.addConstr(sum(float(a)*y for a,y in load)<=sum(float(G.b[i])*z[i] for i in range(n)))
    h.addConstr(sum(z)>=minsize)
    for c in known: h.addConstr(sum(z[i] for i in c)-sum(z[i] for i in range(n) if i not in c)<=len(c)-1)
    h.changeObjectiveSense(highspy.ObjSense.kMaximize); h.run(); I=h.getInfo(); s=h.getSolution().col_value
    c=tuple(i for i in range(n) if s[z[i].index]>.5) if I.primal_solution_status==2 else None
    return c,I.objective_function_value,I.mip_dual_bound
def rmp(cols,val,n):
    A=csc_matrix((np.ones(sum(map(len,cols))),np.concatenate(cols).astype(int),np.cumsum([0]+[len(c) for c in cols])),shape=(n,len(cols)))
    r=linprog(-np.array(val),A_eq=A,b_eq=np.ones(n),bounds=(0,None),method="highs"); return -r.fun,-r.eqlin.marginals,r.x
def ip(cols,val,n,tl=60):
    from scipy.optimize import milp, LinearConstraint, Bounds
    A=csc_matrix((np.ones(sum(map(len,cols))),np.concatenate(cols).astype(int),np.cumsum([0]+[len(c) for c in cols])),shape=(n,len(cols)))
    r=milp(-np.array(val),constraints=LinearConstraint(A,1,1),integrality=np.ones(len(cols)),bounds=Bounds(0,1),options=dict(time_limit=tl,mip_rel_gap=0)); return -r.fun,[cols[i] for i in np.flatnonzero(r.x>.5)],-r.mip_dual_bound
def stable(G,c,tl=60):
    """True / False / None (undecided): is the core of the game restricted to c nonempty?  Yes iff the set-partitioning LP on c has value V(c)."""
    c=tuple(sorted(c))
    if len(c)<=10: return G.core(c) is not None
    H=Game(G.a,G.p[list(c)],G.av[list(c)],G.b[list(c)],G.al); V=H.v(range(len(c))); r=solve(H,k0=3,tl=tl,log=lambda *x:None,lponly=V)
    return True if r["lp_exact"] and r["lp"]<=V+1e-5 else False if r["lp"]>V+1e-5 else None
def solve(G,k0=4,tl=300,log=print,seed=0,lponly=None):
    t=time.time(); el=lambda:time.time()-t; n=G.n; r=np.random.default_rng(seed); cols=[c for k in range(1,k0+1) for c in itertools.combinations(range(n),k)]; val=[G.v(c) for c in cols]; S=set(cols); log(f"  {len(cols)} coalitions up to size {k0} valued {el():.1f}s")
    def add(c):
        c=tuple(sorted(map(int,c)))
        if c in S: return False
        S.add(c); cols.append(c); val.append(G.v(c)); return True
    def heur(pi,k,thr):
        x=0
        for q in range(k):
            z=(r.random(n)<r.uniform(.1,1)).astype(np.int64); z[r.integers(n)]=1; g=search(z,pi,G.p,G.av,G.a,G.b,G.al)
            if g>thr: x+=add(tuple(np.flatnonzero(z)))
        return x
    ub=np.inf; it=0; calls=0
    while el()<tl:
        lp,pi,x=rmp(cols,val,n); it+=1
        if lponly is not None and lp>lponly+1e-5: return dict(lp=lp,lp_exact=False)
        if heur(pi,8,1e-6) or heur(pi,24,1e-6): continue
        c,o,ub=price(G,pi,minsize=k0+1,tl=max(5,tl-el())); calls+=1
        if c and G.v(c)-pi[list(c)].sum()>1e-5: add(c); ub=np.inf; continue
        break
    if lponly is not None: return dict(lp=lp,lp_exact=ub<1e-5)
    tlp=el(); log(f"  LP {lp:.3f}, {it} rounds, {calls} exact pricings, largest reduced cost beyond size {k0}: {ub:.3f}, {tlp:.1f}s"); known=[]
    # integer phase: list the larger coalitions whose reduced cost could still matter, then solve the set-partitioning problem over all of them
    bad=set()                                                                                                       # coalitions with an empty core
    while True:
        good=[i for i,c in enumerate(cols) if c not in bad]; obj,P,_=ip([cols[i] for i in good],[val[i] for i in good],n)
        chk={c:True if len(c)==1 or lp-obj<1e-6 and ub<1e-5 else stable(G,c) for c in P}; e=[c for c in P if chk[c] is False]           # LP = integer value: the dual prices are core payoffs of every group
        if e: bad|=set(e); continue
        allok=all(chk.values())
        need=-(np.floor(lp+1e-6)-obj) if ub<1e-5 else -np.inf
        if ub<1e-5 and need>-1e-6: proved=True; break
        if ub>=1e-5 or el()>tl: proved=False; break
        far=[c for c in cols if len(c)>k0 and G.v(c)-pi[list(c)].sum()>-(lp-obj)-1e-6]; c,o,u=price(G,pi,minsize=k0+1,tl=max(5,tl-el()),known=far); calls+=1
        if u<obj+1-lp-1e-6: proved=True; break                                                                      # no missing coalition fits into a structure worth obj+1
        if c is None or not add(c): proved=False; break
        heur(pi-(lp-obj)/n,4,1e-6)
    return dict(lp=lp,lp_exact=ub<1e-5,time_lp=tlp,stable_value=obj,gap_pct=100*(lp-obj)/obj,proved=proved,all_groups_checked=allok,unstable_dropped=len(bad),structure=P,exact_pricings=calls,time=el(),evals=G.evals)
if __name__=="__main__":
    n,al,seed,tl=int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]); G=Game.random(n,al,seed); r=solve(G,tl=tl); z=sorted(map(len,r.pop("structure")),reverse=True)
    print(json.dumps(dict(n=n,alpha=al,seed=seed,**{k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},sizes=z)))
    if len(sys.argv)>5: open(sys.argv[5],"a").write(json.dumps(dict(n=n,alpha=al,seed=seed,**{k:(float(v) if isinstance(v,float) else v) for k,v in r.items()},sizes=z))+"\n")
