"""psi_p(lam): plant p alone, hours bought at lam(n), sold at lam(n)-w. Exact by backward induction. Bound: S_pq <= phi_p + phi_q."""
from pilot import *
from ally.stay import _ev,_window,_envelope,_simplify
def psi(inst,V0,i,lam):
    c=inst.cfg;d=inst.d[i];K,tau,f,M=inst.K[i],inst.tau[i],inst.f[i],inst.M[i];kap=K-tau;V=[None]*NN;st_=[None]*NN
    for n in range(NN-1,-1,-1):
        bn=c.bT if PERIOD[n]==T else c.b
        sell=max(lam[n]-c.w,0.);buy=min(lam[n],c.co)
        if sell>buy: return np.inf
        xs=np.unique(np.concatenate([[-FAR,0.,FAR]]+[V[m][0] for m in CHILD[n]]));xs=xs[np.concatenate([[True],np.diff(xs)>1e-9])]
        y=c.h*np.maximum(xs,0)+bn*np.maximum(-xs,0)
        for m in CHILD[n]: y=y+PROB[m]/PROB[n]*_ev(V[m],xs)
        s1,s2=c.v+sell,c.v+buy
        R1=_window((xs,y+s1*xs),0,kap);R2=_window((xs,y+s2*xs),kap,M)
        def add(R,sl,cst):
            x=np.unique(R[0]);return (x,_ev(R,x)-sl*x+cst)
        x,yy=_envelope([(-FAR,FAR,(xs,y-K*sell)),(-FAR,FAR,add(R1,s1,f-sell*kap)),(-FAR,FAR,add(R2,s2,f-(s2)*0-buy*kap))])
        sx=np.concatenate([[-FAR],x[1:-1]+d[n],[FAR]]);wy=yy[1:-1];wx=x[1:-1]
        a=(yy[1]-yy[0])/(x[1]-x[0]);b=(yy[-1]-yy[-2])/(x[-1]-x[-2])
        V[n]=_simplify(sx,np.concatenate([[wy[0]+a*(-FAR-d[n]-wx[0])],wy,[wy[-1]+b*(FAR-d[n]-wx[-1])]]))
    return V0-float(_ev(V[0],0.))
def milp(inst,prep,i,lam):  # check: price_sub without IR cap
    K0=prep.alone(i)[0]
    prep._alone[i]=(K0*50,prep.alone(i)[1])
    try: return price_sub(inst,prep,i,lam,False,60,1e-9)[0]-49*K0
    finally: prep._alone[i]=(K0,prep._alone[i][1])
if __name__=="__main__":
    cfg=StayConfig(name="p",N=20,kappa=4.);inst=generate_stay(cfg,0);prep=Prepared(inst);rng=np.random.default_rng(1)
    for i in range(4):
        for r in range(3):
            lam=rng.uniform(0,16,NN);V0=prep.alone(i)[0]
            t=time.time();a=psi(inst,V0,i,lam);t=time.time()-t
            print(i,round(a,3),round(milp(inst,prep,i,lam),3),"%.3fs"%t)
    V0=[prep.alone(i)[0] for i in range(20)]
    for e in [(5,15),(14,16),(8,17),(5,12),(4,6),(8,9),(13,18),(5,19)]:
        L=np.arange(1,20,2.);P={i:[psi(inst,V0[i],i,np.full(NN,l)) for l in L] for i in e}
        noIR=min(P[e[0]][k]+P[e[1]][k] for k in range(len(L)))
        grid=[1,1.15,1.3,1.5,1.75,2,2.5,3]
        def ph(i,l): return min(m*psi(inst,V0[i],i,np.full(NN,l/m)) for m in grid)
        print(e,"no IR %.0f"%noIR,"IR scaled %.0f"%min(ph(e[0],l)+ph(e[1],l) for l in L))
