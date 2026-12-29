"""Three plants, stock stays where a supplier puts it (total fixed). Which split is stable, and what does stability cost?"""
import sys, itertools
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from link_interval import gross, P
S2=list(itertools.combinations(P,2))
def table(D,J):
    J=np.asarray(J,float); return (np.maximum(D-J,0).mean(0).sum(),np.array([gross(D,J,[e]) for e in P]),max(gross(D,J,list(s)) for s in S2),gross(D,J,P))
def state(t,f):
    a,v,g2,g3=t; V=max(0,v.max()-f,g2-2*f,g3-3*f); return a-V,np.maximum(v-f,0).sum()/2-V       # system cost, core gap (<=0: stable)
def normal(_):
    out=[]
    for s in (1.,3.):
        D=10+s*np.random.default_rng(0).normal(size=(60000,3))
        dirs={"hub gets, two give":(1,-.5,-.5),"hub gives, two get":(-1,.5,.5),"one to one":(1,-1,0)}; a=np.linspace(0,1.5,31)*s
        T={n:[table(D,10+x*np.array(d)) for x in a] for n,d in dirs.items()}; v=T["one to one"][0][1].mean()
        for q in (.3,.4,.46,.6,.7,.8,.9):
            f=q*v; line=[]
            for n in dirs:
                z=np.array([state(t,f) for t in T[n]]); w=np.flatnonzero(z[:,1]<=1e-9)
                line.append(f"{n}: "+(f"{a[w[0]]/s:.2f} sd, cost {100*(z[w[0],0]/z[0,0]-1):+.1f}%" if len(w) else "never"))
            out.append(f"sd {s} f/pair gain {q}: equal split {'unstable' if state(T['one to one'][0],f)[1]>1e-9 else 'stable'} | "+" | ".join(line))
    return out
def job(seed):
    r=np.random.default_rng(seed); o=[]; G=[(a,b,30-a-b) for a in range(0,31,2) for b in range(0,31-a,2)]
    for _ in range(14):
        m=r.integers(6,15,3); D=np.maximum(np.rint(m*(1+.4*r.normal(size=(60,3)))),0); eq=(10,10,10); T={J:table(D,J) for J in set(G)|{eq}}
        for q in (.2,.4,.6,.8):
            f=q*T[eq][1].max(); z={J:state(t,f) for J,t in T.items()}; c=min(x[0] for x in z.values()); st=[x[0] for x in z.values() if x[1]<=1e-9]
            best=min(z.values()); o.append((q,z[eq][1]>1e-9,np.mean([x[1]>1e-9 for x in z.values()]),best[1]>1e-9,min(st)/c-1))
    return o
if __name__=="__main__":
    with ProcessPoolExecutor(3) as ex:
        n=ex.submit(normal,0); R=[y for z in ex.map(job,range(9)) for y in z]; print("\n".join(n.result()))
    R=np.array(R,float)
    for q in (.2,.4,.6,.8):
        x=R[R[:,0]==q]; print(f"unequal plants, 60 scenarios, {len(x)} cases, f = {q} of best pair gain: equal split unstable {x[:,1].mean():.2f}; share of splits unstable {x[:,2].mean():.2f}; cheapest split unstable {x[:,3].mean():.2f}; extra cost of the cheapest stable split: mean {100*x[:,4].mean():.2f}%, max {100*x[:,4].max():.2f}%")
