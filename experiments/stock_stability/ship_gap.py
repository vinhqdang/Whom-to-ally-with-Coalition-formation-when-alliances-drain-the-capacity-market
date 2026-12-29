"""How similar must the plants be for low cost and stability to conflict?  240 scenarios; means 10(1+-d), shipping cost 0.5(1+-e)."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from ship_cost import gains, splits, analyse, EPS
def job(a):
    d,e,seed,n=a; r=np.random.default_rng([11,seed]); o=[]
    for _ in range(n):
        cv=r.uniform(.2,.6); z=r.normal(size=(40,3)); z=np.vstack([z[:,p] for p in((0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0))])
        w=r.permutation([-1,0,1]); u=r.permutation([-1,0,1]); D=np.maximum(np.rint(10*(1+d*w)*(1+cv*z)),0).astype(int); T=int(round(D.sum(1).mean()*r.choice([.8,1.,1.2]))); J=splits(T); G,al=gains(D,J,.5*(1+e*u))
        ref=np.abs(J-D.mean(0)*T/D.sum(1).mean()).sum(1).argmin(); v=G[ref,:3].max()
        if v<=EPS: continue
        for h in(.2,.4,.6,.8):
            m,best,st,cs,net,gap=analyse(G,al,h*v); o.append((not st[best].any(),cs/m-1))
    return (d,e),np.array(o,float)
if __name__=="__main__":
    K=[(d,0.) for d in(0,.05,.1,.2,.3,.5)]+[(0.,e) for e in(.05,.1,.2,.4)]+[(.1,.1),(.2,.2),(.4,.4)]
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(job,[(*c,s,30) for c in K for s in range(4)]))
    for c in K:
        x=np.vstack([y[1] for y in R if y[0]==c]); b=x[:,0]>0
        print(f"means differ by +-{100*c[0]:.0f}%, shipping by +-{100*c[1]:.0f}%: {len(x)//4} instances, conflict {100*b.mean():.1f}%, extra cost then mean {100*x[b,1].mean() if b.any() else 0:.2f}% max {100*x[b,1].max() if b.any() else 0:.2f}%")
