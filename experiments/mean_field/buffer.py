"""Mean-field model: plants choose a stock level once, demand moves, partners may be changed.  Does stock hold partnerships together, and is there enough of it?
Demand per unit time: level 10+a*z plus normal noise; z in -2..2 moves like an Ehrenfest chain (rate nu; stationary binomial).  Cost: h per unit left, 1 per unit short.
A pair pools: its gain g(z,z') is the saving, split equally.  Every plant meets a random plant at rate lam; both form a new pair iff each gains more than f/2 (link cost shared),
leaving their present partners without compensation; pairs break by themselves at rate dl.  Acceptance has a small random taste (logistic, scale ETA) so that equilibria exist and are smooth.
Stock is judged by the long-run average payoff; switching decisions use discount rate R."""
import sys
import numpy as np
from scipy.stats import norm
from concurrent.futures import ProcessPoolExecutor
M=5; Z=np.arange(M)-2.; R=.02; NS=1.5
S1=np.arange(M); PZ=np.repeat(np.arange(M),M); PW=np.tile(np.arange(M),M); PI=lambda z,w:M+M*z+w
ZK=np.r_[S1,PZ]; N=M+M*M; SW=np.array([PI(w,z) for z,w in zip(PZ,PW)])           # index of the partner's own state
def nv(q,m,s,h): x=(q-m)/s; L=s*(norm.pdf(x)-x*norm.sf(x)); return h*(q-m+L)+L
class Env:
    def __init__(S,h,a,nu,lam,dl,f):
        S.h,S.a,S.nu,S.lam,S.dl,S.f=h,a,nu,lam,dl,f; S.D=10+a*Z; S.eta=.02*a
        B=np.zeros((M,M))
        for i in range(M):
            if i<M-1: B[i,i+1]=nu*(M-1-i)
            if i>0: B[i,i-1]=nu*i
        S.B=B; Q=np.zeros((N,N)); Q[:M,:M]=B
        for z in range(M):
            for w in range(M):
                k=PI(z,w); Q[k,z]+=dl
                for y in range(M): Q[k,PI(y,w)]+=B[z,y]; Q[k,PI(z,y)]+=B[w,y]
        S.Q0=Q
    def c(S,q): return nv(q,S.D,NS,S.h)
    def flow(S,q,p):
        """payoff per unit time of a plant with stock q whose partner has stock p, all states"""
        c,e=S.c(q),S.c(p); c2=nv(q+p,S.D[PZ]+S.D[PW],NS*2**.5,S.h); return np.r_[-c,-c[PZ]+(c[PZ]+e[PW]-c2)/2]
def sig(x): return 1/(1+np.exp(-np.clip(x,-40,40)))
def chain(E,q,p,x,V,acc_me,acc_he,left):
    """generator and flow of a plant of type (q) facing partners (p); x population; acc_*[k,l] acceptance; left[k]: rate at which the partner leaves"""
    m=E.lam*x[None,:]*acc_me*acc_he; Q=E.Q0.copy(); pay=E.flow(q,p)-E.f/2*m.sum(1)
    for l in range(N): Q[np.arange(N),M+M*ZK+ZK[l]]+=m[:,l]
    Q[M+np.arange(M*M),PZ]+=left[M:]
    return Q,pay
def gain(E,Vnew,Vcur,tau):
    """gain of a plant in state k from pairing with one in state l; tau: charge for leaving a partner"""
    g=Vnew[M+M*ZK[:,None]+ZK[None,:]]-E.f/2-Vcur[:,None]; g[M:]-=tau; return sig(g/E.eta)
def gain_of(E,gn): g=sig(gn/E.eta); g[:,M:]*=float(gain(E,np.full(N,1e9),np.zeros(N),0.)[M,0]>0); return g
def values(Q,pay): return np.linalg.solve((R+Q.sum(1))*np.eye(N)-Q,pay)
def statd(Q): A=(Q-np.diag(Q.sum(1))).T; A[-1]=1; b=np.zeros(N); b[-1]=1; return np.linalg.solve(A,b)
def population(E,q,tau=0.,init=None,it=4000):
    x,V=init if init else (np.r_[np.ones(M),np.zeros(M*M)]/M,values(E.Q0,E.flow(q,q)))
    dm=.3
    for n in range(it):
        A=gain(E,V,V,tau); T=A*A.T; r=E.lam*(T*x[None,:]).sum(1); left=np.zeros(N); left[M:]=r[SW]
        Q,pay=chain(E,q,q,x,V,A,A.T,left); V2=values(Q,pay); x2=statd(Q); err=max(abs(V2-V).max()/E.a,abs(x2-x).max())
        if err<1e-9: return x,V,float(x@pay),dict(A=A,left=left,single=x[:M].sum(),leave=float(x[M:]@r[M:]))
        if n==1500: dm=.05
        V=V+dm*(V2-V); x=x+dm*(x2-x)
    return None
def deviator(E,q,p,x,V):
    """long-run average payoff of one plant with stock q among plants with stock p"""
    v=V.copy(); w=V[M:].copy(); al=np.eye(N)
    fl_w=E.flow(p,q)
    for n in range(4000):
        # w[k]: value of a normal plant paired with the deviator, own state first
        Vn=np.r_[np.zeros(M),w]; me=gain(E,v,v,0.); gn=Vn[M+M*ZK[None,:]+ZK[:,None]]-E.f/2-V[None,:]; he=gain_of(E,gn)      # [deviator state, met plant's state]
        # partner of the deviator meets ordinary plants
        cur=np.r_[V[:M],w]; a1=gain(E,V,cur,0.); a2=gain(E,V,V,0.).T; rp=E.lam*(a1*a2*x[None,:]).sum(1)
        left=np.zeros(N); left[M:]=rp[SW]; Q,pay=chain(E,q,p,x,v,me,he,left); v2=values(Q,pay)
        # value of the partner: moves to ordinary pairs, is left when the deviator moves
        rd=E.lam*(me*he*x[None,:]).sum(1); mm=E.lam*a1*a2*x[None,:]
        Qs=E.Q0[M:,M:]; ext=(mm[M:]*(V[M+M*ZK[M:,None]+ZK[None,:]]-E.f/2)).sum(1)+(E.dl+rd[SW])*V[PZ]
        tot=mm[M:].sum(1)+E.dl+rd[SW]+Qs.sum(1); w2=np.linalg.solve((R+tot)*np.eye(M*M)-Qs,fl_w[M:]+ext)
        err=max(abs(v2-v).max(),abs(w2-w).max())/E.a; v=v+.5*(v2-v); w=w+.5*(w2-w)
        if err<1e-10: return float(statd(Q)@pay)
    return None
def solve(E,short=False):
    from scipy.optimize import brentq, minimize_scalar
    lo,hi=10-2.5*E.a,10+2.5*E.a; e=.05*E.a; st={}
    def pop(q,t=0.):
        k=(round(q,9),round(t,9))
        if k not in st:
            st[k]=population(E,q,t)
            if st[k] is None: raise RuntimeError
        return st[k]
    def d(q):
        x,V,*_=pop(q); a,b=deviator(E,q+e,q,x,V),deviator(E,q-e,q,x,V)
        if a is None or b is None: raise RuntimeError("deviator did not converge")
        return (a-b)/(2*e)
    g=np.linspace(lo,hi,9); y=[d(t) for t in g]; roots=[brentq(d,g[i],g[i+1],xtol=1e-4*E.a) for i in range(8) if y[i]>0>=y[i+1]]
    W=lambda q,t=0.:pop(q,t)[2]
    def best(t): z=max(np.linspace(lo,hi,9),key=lambda q:W(q,t)); r=minimize_scalar(lambda q:-W(q,t),bounds=(max(lo,z-.7*E.a),min(hi,z+.7*E.a)),method="bounded",options=dict(xatol=1e-4*E.a)); return r.x,-r.fun
    qs,Ws=best(0.); alone=max(-(E.c(q)@np.array([1,4,6,4,1])/16) for q in np.linspace(lo,hi,400))
    if short:
        qe=min(roots,key=lambda q:W(q)) if roots else np.nan; return dict(n=len(roots),qe=qe,We=W(qe) if roots else np.nan,qs=qs,Ws=Ws,alone=alone)
    T=[(t,)+best(t*E.f) for t in(0.,.25,.5,1.,2.,4.)]; tb=max(T,key=lambda z:z[2]); qe=min(roots,key=lambda q:W(q)) if roots else np.nan
    qt=[(t,W(qe,t*E.f)) for t in(0.,.25,.5,1.,2.,4.)]
    i=pop(qe)[3]; j=pop(min(qe+.5*E.a,hi))[3]
    return dict(n=len(roots),qe=qe,We=W(qe),qs=qs,Ws=Ws,qb=tb[1],Wb=tb[2],tau=tb[0],Wt=max(z[1] for z in qt),alone=alone,leave=i["leave"],leave_up=j["leave"],single=i["single"])
def draw(seed):
    r=np.random.default_rng(seed); a=3.; h=float(r.choice([.05,.15,.4])); nu,lam,dl=np.exp(r.uniform(np.log([.05,.5,.01]),np.log([1.,20.,.2]))); g=.3*a*(1+h)
    return dict(h=h,a=a,nu=float(nu),lam=float(lam),dl=float(dl),f=float(r.uniform(.05,2.)*g/(2*nu+dl)))
def job(seed):
    p=draw(seed)
    try: return seed,p,solve(Env(**p))
    except (RuntimeError,np.linalg.LinAlgError,ValueError) as ex: return seed,p,None
if __name__=="__main__":
    import time; t=time.time(); print(job(int(sys.argv[1]) if len(sys.argv)>1 else 0)); print(time.time()-t)
