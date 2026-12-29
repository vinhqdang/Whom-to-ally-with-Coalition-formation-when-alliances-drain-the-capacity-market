"""Numerical checks of theory/stock_position.tex and frequency of each case on random data."""
import sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor
PA=((0,1,2),(0,2,1),(1,2,0)); EPS=1e-9
def C(D,T,z): return np.maximum(D[:,T].sum(1)-z,0).mean()
def gain(D,J,i,j): return C(D,[i],J[i])+C(D,[j],J[j])-C(D,[i,j],J[i]+J[j])
def margin(D,I,i,j,k,t):
    J=list(I); J[i]-=t; J[j]+=t
    return gain(D,J,i,j)-gain(D,J,i,k)-gain(D,J,j,k)
def tau(D,I,i,j,k):
    """least |t| with margin>=0; data are integer, so the margin is linear between integers"""
    best=np.inf
    for s,end in((1,I[i]),(-1,I[j])):
        a=margin(D,I,i,j,k,0)
        if a>=-EPS: return 0.
        for t in range(1,int(end)+1):
            b=margin(D,I,i,j,k,s*t)
            if b>=-EPS: best=min(best,t-1+(-a)/(b-a) if b>a else t); break
            a=b
    return best
def stable(W): return [p for p in range(3) if 2*W[p]>=sum(W)-EPS]
def worth(v,T,c,th=0.): return np.array([max(th*v[p],v[p]-c*T[p] if np.isfinite(T[p]) else 0.) for p in range(3)])
def instance(r,kind):
    D=r.integers(0,21,(5,3)) if kind!="narrow" else r.integers(5,16,(5,3))
    I=[10,10,10] if kind=="narrow" else [int(x) for x in r.integers(*((1,9) if kind=="scarce" else (3,18)),3)]
    return D,I
def job(a):
    kind,seed,n=a; r=np.random.default_rng(seed); o=dict(draws=n,unstable=0,all_prot=0,one_not=0,none_real=0,mid=0,bad=0); ratio=[]
    ths=(.1,.25,.5,.75); fl=[0]*4
    for _ in range(n):
        D,I=instance(r,kind); v=np.array([gain(D,I,i,j) for i,j,k in PA])
        if 2*v.max()>=v.sum()-1e-7: continue
        o["unstable"]+=1; T=np.array([tau(D,I,*p) for p in PA]); W0=worth(v,T,0.)
        if np.isfinite(T).all():
            o["all_prot"]+=1; o["bad"]+=bool(stable(W0))          # Theorem 1
            cb=v/T; hi=cb.max(); q=[((v.sum()-2*v[p])/(T.sum()-2*T[p])) for p in range(3) if T.sum()-2*T[p]>1e-12]; ch=min(q)
            o["bad"]+=not(0<ch<=cb.min()+1e-7)
            for c in np.linspace(0,hi*1.2,60):                      # Theorem 2
                if min(abs(c-ch),abs(c-hi))<1e-6*hi: continue
                W=worth(v,T,c); s=[p for p in stable(W) if W[p]>1e-9]
                o["bad"]+=bool(s)!=(ch<c<hi)
            if ch<hi-1e-7: o["mid"]+=1
            ratio.append(ch/hi)
        else:
            o["one_not"]+=1; s=stable(W0); o["bad"]+=not s
            if W0.max()<=EPS: o["none_real"]+=1
        f=v[np.isfinite(T)]/T[np.isfinite(T)]; grid=np.linspace(0,1.05*f.max(),200) if len(f) else [0.]
        for h,th in enumerate(ths):
            fl[h]+=any(any(W[p]>th*v[p]+1e-9 for p in stable(W)) for W in(worth(v,T,c,th) for c in grid))
    return kind,o,fl,ratio
def prop_sym():
    err=0.
    for p in np.linspace(.05,.95,19):
        for m in np.linspace(.02,.98,49):
            c1=lambda z:p*max(1-z,0); c2=lambda z:p*p*max(2-z,0)+2*p*(1-p)*max(1-z,0)
            best=max(c2(m-t+m)+c2(m+t+m)-c2(2*m)-2*c1(m) for t in np.linspace(-m,m,41))
            f=-2*p*(1-p)*m if m<=1/3 else -2*p*(1-p)*(1-2*m) if m<=.5 else 0. if m<=2/3 else p*p*(3*m-2)
            err=max(err,abs(best-f))
    return err
if __name__=="__main__":
    print("equal plants, closed form, largest error: %.1e"%prop_sym())
    D=np.array([[14,4,0],[4,14,0],[14,14,0],[4,4,0]]);I=[10,10,40]
    print("rich example: gains",[float(gain(D,I,i,j)) for i,j,k in PA],"least move",[float(tau(D,I,*p)) for p in PA])
    D=np.array([[9,11,11],[11,9,11],[11,11,9]]);I=[10]*3
    print("equal example: gains",[round(float(gain(D,I,i,j)),4) for i,j,k in PA],"least move",[round(float(tau(D,I,*p)),4) for p in PA])
    jobs=[(k,100*q+s,400) for q,k in enumerate(("narrow","random","scarce")) for s in range(4)]
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(job,jobs))
    for k in("narrow","random","scarce"):
        A=[x for x in R if x[0]==k]; o={q:sum(x[1][q] for x in A) for q in A[0][1]}; fl=np.sum([x[2] for x in A],0); ra=np.concatenate([x[3] for x in A])
        print(k,o,"median c_hat/c_max %.2f"%np.median(ra),"| real protected alliance at some c with floor theta .1/.25/.5/.75:",np.round(fl/o["unstable"],3))
