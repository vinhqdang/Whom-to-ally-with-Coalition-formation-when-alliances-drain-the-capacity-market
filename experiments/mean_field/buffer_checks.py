"""Checks of buffer.py.  sim SEED: finite population, event by event, at the computed equilibrium.
glue A B FILE: same instances when nobody may leave a partner (acceptance is zero for paired plants): does over- or under-stocking come from switching?"""
import sys, json, time
import numpy as np
import buffer as B
from buffer import *
def sim(seed,N=1500,H=400.,q=None):
    E=Env(**draw(seed)); q=q or 11.5; x,V,w,i=population(E,q); A=i["A"]; r=np.random.default_rng(seed)
    z=r.integers(0,M,N); mate=np.full(N,-1); fl=E.flow(q,q); t=0.; T0=H/4; acc=0.; sing=0.; T=0.; cost=0.; leave=0
    st=lambda k:int(z[k]) if mate[k]<0 else M+M*int(z[k])+int(z[mate[k]])
    F=sum(fl[st(k)] for k in range(N)); ns=N; R=N*(E.nu*(M-1)+E.lam/2+E.dl/2)
    while t<H:
        d=r.exponential(1/R)
        if t>T0: acc+=F*d; sing+=ns*d; T+=d
        t+=d; u=r.uniform(0,R); k=int(r.integers(N)); grp=[k]+([int(mate[k])] if mate[k]>=0 else [])
        if u<N*E.nu*(M-1):
            c=int(z[k]); new=c+1 if r.uniform()<(M-1-c)/(M-1) else c-1; F-=sum(fl[st(g)] for g in grp); z[k]=new; F+=sum(fl[st(g)] for g in grp)
        elif u<N*(E.nu*(M-1)+E.dl/2):
            if len(grp)==2: F-=sum(fl[st(g)] for g in grp); mate[grp]=-1; ns+=2; F+=sum(fl[st(g)] for g in grp)
        else:
            j=int(r.integers(N))
            if j==k or mate[k]==j: continue
            a,b=st(k),st(j)
            if r.uniform()<A[a,b]*A[b,a]:
                G=set(grp)|{j}|({int(mate[j])} if mate[j]>=0 else set()); F-=sum(fl[st(g)] for g in G); ns-=sum(mate[g]<0 for g in G)
                for g in G: mate[g]=-1
                mate[k]=j; mate[j]=k; F+=sum(fl[st(g)] for g in G); ns+=len(G)-2
                if t>T0: cost+=E.f; leave+=len(G)-2
    print(f"seed {seed}: average payoff formula {w:.4f} simulation {(acc-cost)/(N*T):.4f} | single {i['single']:.4f} {sing/(N*T):.4f} | left by partner per unit time {i['leave']:.4f} {leave/(N*T):.4f}",flush=True)
def glue(a,b,out,limit=240):
    old=B.gain
    def stay(E,Vn,Vc,tau): g=old(E,Vn,Vc,tau).copy(); g[M:]=0; return g
    B.gain=stay; t=time.time()
    with open(out,"a") as f:
        for s in range(a,b):
            if time.time()-t>limit: break
            try: r=B.solve(Env(**draw(s)),short=True)
            except (RuntimeError,np.linalg.LinAlgError,ValueError): r=None
            f.write(json.dumps(dict(seed=s,r={k:float(v) for k,v in r.items()} if r else None))+"\n"); f.flush()
if __name__=="__main__":
    if sys.argv[1]=="sim": sim(int(sys.argv[2]))
    else: glue(int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
