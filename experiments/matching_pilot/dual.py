from price import *
from ally.stay import _ev,_window,_envelope,_simplify
from scipy.optimize import linprog
def psig(inst,V0,i,lam):
    """value and subgradient of psi"""
    c=inst.cfg;d=inst.d[i];K,tau,f,M=inst.K[i],inst.tau[i],inst.f[i],inst.M[i];kap=K-tau;V=[None]*NN;HC=[None]*NN
    sell=np.maximum(lam-c.w,0.);buy=np.minimum(lam,c.co)
    for n in range(NN-1,-1,-1):
        bn=c.bT if PERIOD[n]==T else c.b
        xs=np.unique(np.concatenate([[-FAR,0.,FAR]]+[V[m][0] for m in CHILD[n]]));xs=xs[np.concatenate([[True],np.diff(xs)>1e-9])]
        y=c.h*np.maximum(xs,0)+bn*np.maximum(-xs,0)
        for m in CHILD[n]: y=y+PROB[m]/PROB[n]*_ev(V[m],xs)
        HC[n]=(xs,y)
        if n==0: break
        s1,s2=c.v+sell[n],c.v+buy[n]
        R1=_window((xs,y+s1*xs),0,kap);R2=_window((xs,y+s2*xs),kap,M)
        def add(R,sl,cst):
            x=np.unique(R[0]);return (x,_ev(R,x)-sl*x+cst)
        x,yy=_envelope([(-FAR,FAR,(xs,y-K*sell[n])),(-FAR,FAR,add(R1,s1,f-sell[n]*kap)),(-FAR,FAR,add(R2,s2,f-buy[n]*kap))])
        sx=np.concatenate([[-FAR],x[1:-1]+d[n],[FAR]]);wy=yy[1:-1];wx=x[1:-1]
        a=(yy[1]-yy[0])/(x[1]-x[0]);b=(yy[-1]-yy[-2])/(x[-1]-x[-2])
        V[n]=_simplify(sx,np.concatenate([[wy[0]+a*(-FAR-d[n]-wx[0])],wy,[wy[-1]+b*(FAR-d[n]-wx[-1])]]))
    g=np.zeros(NN);s=np.zeros(NN);val=None
    for n in range(NN):
        u=(0. if n==0 else s[PARENT[n]])-d[n];xs,y=HC[n]
        t=np.concatenate([[u,u+kap,u+M],xs[(xs>u)&(xs<u+M)]]);x=t-u
        cost=f+c.v*x+np.where(x<=kap,-(kap-x)*sell[n],(x-kap)*buy[n])+_ev(HC[n],t)
        k=int(np.argmin(cost));c0=float(_ev(HC[n],u))-K*sell[n]
        if c0<=cost[k]: s[n]=u;net=K
        else: s[n]=t[k];net=kap-x[k]
        if n==0: val=min(c0,cost[k])
        if net>0 and lam[n]>c.w: g[n]=PROB[n]*net
        if net<0 and lam[n]<c.co: g[n]=PROB[n]*net
    return V0-val,g
def opt(inst,V0,e,iters=30,lam=None,log=None):
    ub=inst.cfg.co+inst.cfg.w; best=np.inf;cuts=[];lam=np.full(NN,9.) if lam is None else lam;r=4.;c=lam
    for it in range(iters):
        v=0;g=0
        for p in e: a,b=psig(inst,V0[p],p,lam);v+=a;g=g+b
        cuts.append((v,g,lam))
        if v<best-1e-6: best,c=v,lam;r=min(r*1.3,8)
        else: r*=.6
        if log is not None: log.append(best)
        A=np.array([np.append(gg,-1) for _,gg,_ in cuts]);B=np.array([gg@l-vv for vv,gg,l in cuts])
        z=linprog(np.append(np.zeros(NN),1),A_ub=A,b_ub=B,bounds=[(max(0,x-r),min(ub,x+r)) for x in c]+[(None,None)],method="highs")
        if best-z.fun<1e-3*best and r>1: break
        lam=z.x[:NN]
    return best,c
if __name__=="__main__":
    cfg=StayConfig(name="p",N=20,kappa=4.);inst=generate_stay(cfg,0);prep=Prepared(inst);V0=[prep.alone(i)[0] for i in range(20)]
    l=np.random.default_rng(2).uniform(6,14,NN);v,g=psig(inst,V0[3],3,l);print(v,psi(inst,V0[3],3,l),abs(g-[(psi(inst,V0[3],3,l+1e-4*np.eye(NN)[k])-v)/1e-4 for k in range(NN)]).max())
    for e in [(5,15),(14,16),(8,17),(5,12),(4,6),(8,9),(13,18),(5,19)]:
        L=[];t=time.time();b,_=opt(inst,V0,e,40,log=L);print(e,[round(L[k]) for k in (0,5,10,20,len(L)-1) if k<len(L)],len(L),"%.1fs"%(time.time()-t))
