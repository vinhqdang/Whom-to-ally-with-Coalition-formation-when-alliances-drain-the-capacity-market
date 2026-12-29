import sys,os,time,itertools
os.environ["OMP_NUM_THREADS"]="1"
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path[:0]=[R+"/src"]
import numpy as np
from concurrent.futures import ProcessPoolExecutor
import ally.stay as st
from ally.stay import *
from ally.stay import _solve,_Builder
G,D=0.5,0.001
def price_sub(inst,prep,pl,lam,leave=True,tl=20,gap=1e-3):
    """max over plant pl's own plans of V0 - C(root) + sum p(n) lam(n) (g - r); returns upper bound, g-r"""
    cfg=inst.cfg; bc=bcost(cfg); K0=prep.alone(pl)[0]; b=_Builder(); V={}
    for n in range(NN):
        V[n]=dict(y=b.var(0,1,0,True),x=b.var(),o=b.var(),I=b.var(),B=b.var(),s=b.var(-np.inf),
                  g=b.var(0,np.inf,-PROB[n]*lam[n]),r=b.var(0,inst.M[pl]+inst.tau[pl],PROB[n]*lam[n]),C=b.var(0,K0/PROB[n],1.0 if n==0 else 0.0))
    for n in range(NN):
        v=V[n];p=PARENT[n];d=inst.d[pl,n]
        b.row([(v["s"],1),(v["x"],-1)]+([] if p<0 else [(V[p]["s"],-1)]),-d,-d)
        b.row([(v["I"],1),(v["B"],-1),(v["s"],-1)],0,0)
        b.row([(v["x"],1),(v["y"],-inst.M[pl])],-np.inf,0)
        b.row([(v["x"],1),(v["y"],inst.tau[pl]),(v["g"],1),(v["o"],-1),(v["r"],-1)],-np.inf,inst.K[pl])
        b.row([(v["C"],1),(v["y"],-inst.f[pl]),(v["x"],-cfg.v),(v["o"],-cfg.co),(v["I"],-cfg.h),(v["B"],-bc[n]),(v["g"],-cfg.w)]+[(V[m]["C"],-PROB[m]/PROB[n]) for m in CHILD[n]],0,0)
    if leave:
        for n in range(1,NN):
            par=PARENT[n];F=prep.V(pl)[n];zs=[];sk_=[];hk_=[]
            for a,bb,lines in groups(F,-float(inst.cum[pl,par]),float(inst.M[pl])):
                z=b.var(0,1,0,True);sk=b.var(-np.inf);hk=b.var(-np.inf)
                b.row([(sk,1),(z,-a)],0,np.inf);b.row([(sk,1),(z,-bb)],-np.inf,0)
                for al,m in lines:b.row([(hk,1),(z,-al),(sk,-m)],-np.inf,0)
                zs.append(z);sk_.append(sk);hk_.append(hk)
            b.row([(z,1) for z in zs],1,1);b.row([(k,1) for k in sk_]+[(V[par]["s"],-1)],0,0)
            b.row([(V[n]["C"],1),(V[0]["C"],G)]+[(k,-1) for k in hk_],-np.inf,(G+D)*K0)
    r=_solve(b,tl,gap*K0)
    return K0-r.bound, np.array([r.x[V[n]["g"]]-r.x[V[n]["r"]] for n in range(NN)]), r.time
def one(a):
    k,seed,kind,i,j=a
    cfg=StayConfig(name="p",N=20,kappa=k); inst=generate_stay(cfg,seed); prep=Prepared(inst)
    if kind=="price":
        lam=np.full(NN,float(j)); out=[]
        for lv in(True,False): u,gr,t=price_sub(inst,prep,i,lam,lv); out+=[round(u,1),round(t,2)]
        return a,out
    prep._ir[("ir",i,j)]={"S_inc":0}
    t0=time.time(); r=solve_pair(inst,i,j,"stay",gamma=G,delta=D,abs_gap=1.0,time_limit=60,prep=prep)
    return a,[round(prep.alone(i)[0]+prep.alone(j)[0]),round(r["S_inc"],1),round(r["S_ub"],1),r["status"][:7],round(r["time"],1),r["nodes"]]
if __name__=="__main__":
    J=[]
    rng=np.random.default_rng(0)
    prs=[tuple(p) for p in rng.permutation(list(itertools.combinations(range(20),2)))[:8]]
    for k in(1.0,4.0):
        J+=[(k,0,"pair",int(i),int(j)) for i,j in prs]
        J+=[(k,0,"price",i,l) for i in range(3) for l in(5,10)]
    with ProcessPoolExecutor(4) as p:
        for r in p.map(one,J): print(*r,flush=True)
