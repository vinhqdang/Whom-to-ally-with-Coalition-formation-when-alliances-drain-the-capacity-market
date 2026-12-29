"""Three plants, integer data, stock stays where the supplier puts it.  Is some cheapest split (total T fixed) always stable?  No: see the exact example.
Exact: component costs are convex and piecewise linear with integer breakpoints; inside a linked pair the stability margin is convex in the split, so its ends suffice."""
import sys, itertools, collections
import numpy as np
from concurrent.futures import ProcessPoolExecutor
def cost_tables(D,T):
    z=np.arange(T+1); return {S:np.maximum(D[:,S].sum(1)[:,None]-z,0).mean(0) for S in ((0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2))}
def cheapest(C,T,f):
    z=np.arange(T+1); best=[(C[0,1,2][T]+2*f,"all",None)]
    for (a,b),k in (((0,1),2),((0,2),1),((1,2),0)):
        c=C[a,b]+f+C[k,][T-z]; t=int(c.argmin()); best+=[(c[u],"pair",(a,b,k,int(u))) for u in np.flatnonzero(c<c[t]+1e-10)]
    A=C[0,][:,None]+C[1,][None,:]; s=z[:,None]+z[None,:]; X=np.where(s<=T,A+C[2,][np.clip(T-s,0,T)],np.inf); best.append((X.min(),"none",None))
    m=min(x[0] for x in best); return m,[x for x in best if x[0]<m+1e-9]
def pair_cost(C,i,j,x,y,f):
    i,j,x,y=(i,j,x,y) if i<j else (j,i,y,x); return min(C[i,j][x+y]+f,C[i,][x]+C[j,][y])
def margin(C,m,a,b,k,xa,xb,xk,f): return pair_cost(C,a,b,xa,xb,f)+pair_cost(C,a,k,xa,xk,f)+pair_cost(C,b,k,xb,xk,f)-2*m
def stable_cost(C,T,f):
    """least joint cost over stable integer splits (upper bound on the true value), exact joint cost at every split"""
    b=np.inf
    for x in itertools.product(range(T+1),repeat=2):
        if sum(x)>T: continue
        J=(*x,T-sum(x)); al=sum(C[i,][J[i]] for i in range(3)); p=[(pair_cost(C,i,j,J[i],J[j],f),k,i,j) for i,j,k in((0,1,2),(0,2,1),(1,2,0))]
        yield J,al,p
def job(a):
    q,seed,n=a; r=np.random.default_rng([q,seed]); tot=bad=0; price=[]
    for _ in range(n):
        D=r.integers(0,9,(q,3)); T=int(round(D.sum(1).mean()*r.uniform(.6,1.4)))
        if T<3: continue
        C=cost_tables(D,T); t=T//3; v=max(C[i,][t]+C[j,][t]-C[i,j][2*t] for i,j in((0,1),(0,2),(1,2))); f=float(r.uniform(0,max(v,1e-3)))
        tot+=1; m,best=cheapest(C,T,f)
        if {x[1] for x in best}!={"pair"}: continue          # a stable cheapest split exists by proof
        g=max(max(margin(C,m,a1,b,k,t,0,T-t,f),margin(C,m,a1,b,k,0,t,T-t,f)) for _,_,(a1,b,k,t) in best)
        if g>=-1e-9: continue
        bad+=1; c=C[0,1,2][T]+2*f                              # everything in one hub: always stable
        for J,al,p in stable_cost(C,T,f):
            up=min([al]+[pc+C[k,][J[k]] for pc,k,_,_ in p]+([C[0,1,2][T]+2*f] if max(J)==T else []))   # joint cost without two-link plans (upper bound)
            if sum(x[0] for x in p)>=2*up-1e-9: c=min(c,up)
        price.append(c/m-1)
    return q,tot,bad,price
def exact_example():
    from link_costs import value, core_gap, subsets
    D=[[3,1,7],[0,3,0],[8,7,3],[4,0,0],[2,2,7],[0,4,8]]; f=.25; c={}; g={}
    for J in itertools.product(range(9),repeat=2):
        if sum(J)>8: continue
        J=(*J,8-sum(J)); v={S:value(D,J,S,f) for S in subsets(3)}; c[J]=sum(max(d[i]-J[i],0) for d in D for i in range(3))/6-v[0,1,2]; g[J]=core_gap(v,3)
    C=cost_tables(np.array(D),8); m0,b0=cheapest(C,8,f)
    print("detector on the example: best margin %.4f (negative: found)"%max(max(margin(C,m0,a1,b,k,t,0,8-t,f),margin(C,m0,a1,b,k,0,t,8-t,f)) for _,kd,x in b0 if kd=="pair" for a1,b,k,t in [x]))
    m=min(c.values()); best=[J for J in c if c[J]<m+1e-9]
    print("example, integer splits: least cost %.4f at"%m,best,"core gaps",[round(g[J],4) for J in best],"| least cost of a stable split %.4f"%min(c[J] for J in c if g[J]<1e-9))
if __name__=="__main__":
    exact_example()
    with ProcessPoolExecutor(3) as ex: R=list(ex.map(job,[(q,s,2500) for q in (3,5,10,30,100) for s in range(3)]))
    for q in (3,5,10,30,100):
        x=[y for y in R if y[0]==q]; t=sum(y[1] for y in x); b=sum(y[2] for y in x); pr=np.array(sum((y[3] for y in x),[]))
        print(f"{q} scenarios: {t} cases, no cheapest split stable in {b} ({100*b/t:.2f}%)"+(f"; extra cost of stability at most: mean {100*pr.mean():.2f}%, max {100*pr.max():.2f}%" if b else ""))
