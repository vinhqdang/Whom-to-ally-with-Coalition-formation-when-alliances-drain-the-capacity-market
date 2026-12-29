"""Stationary mean-field model of partner switching.  A plant is long or short of goods and flips at rate nu.
A pair gains 1 per unit time only while one is long and the other short (state C, good); otherwise it is idle (state B, bad).
A plant meets a plant of a given group at rate lam*(mass of the group); pairs break by themselves at rate dl; a new link costs f (shared equally); equal split of gains.
Policy (A,W): A=1 if single plants of the same type link up; W=1 if a plant in a bad pair leaves it for a plant of the opposite type.
Rules for leaving: 'free' (the partner left behind gets nothing), 'pay' (leaving happens iff all plants involved gain in total, partner left behind included)."""
import sys, itertools
import numpy as np
POL=list(itertools.product((0,1),(0,1)))
def steady(A,W,nu,lam,dl):
    x=np.array([1.,0.,0.])                                   # shares of plants: single, good pair, bad pair
    for _ in range(20000):
        s,c,b=x; Q=rates(A,W,nu,lam,dl,s,b); y=np.linalg.solve(np.vstack([(Q-np.diag(Q.sum(1))).T[:2],np.ones(3)]),[0,0,1])
        if abs(y-x).max()<1e-12: return y
        x=.5*(x+y)
    raise RuntimeError("no steady state")
def rates(A,W,nu,lam,dl,s,b):
    h=lam/2; Q=np.zeros((3,3))
    Q[0,1]=h*(s+W*b); Q[0,2]=A*h*s
    Q[1,2]=2*nu; Q[1,0]=dl
    Q[2,1]=2*nu+W*h*(s+b); Q[2,0]=dl+W*h*(s+b)               # left by the partner
    return Q
def outcome(A,W,nu,lam,dl,f,r):
    s,c,b=x=steady(A,W,nu,lam,dl); Q=rates(A,W,nu,lam,dl,s,b); h=lam/2
    pay=np.array([-f/2*(h*(s+W*b)+A*h*s),.5,-f/2*W*h*(s+b)]); V=np.linalg.solve(np.diag(r+Q.sum(1))-Q,pay)
    return x,V,float(x@pay)
def equilibria(nu,lam,dl,f,r,rule):
    out=[]
    for A,W in POL:
        x,(U,VC,VB),w=outcome(A,W,nu,lam,dl,f,r); 
        if VC-f/2<U-1e-12: continue
        if rule=="free": g=VC-f/2-VB
        else: g=min(VC-f/2-VB,VC-f/2-VB+(U-VB))             # leaving for a single plant / for a plant that also leaves its partner (per initiating plant)
        a=VB-f/2-U
        if (g>=0)==bool(W) and (a>=0)==bool(A): out.append((A,W,w,x))
    return out
def simulate(A,W,nu,lam,dl,f,N=2000,H=60.,seed=0):
    """finite population, event by event: checks shares and welfare"""
    r=np.random.default_rng(seed); typ=r.integers(0,2,N); mate=np.full(N,-1); t=0.; acc=np.zeros(3); links=0; T0=H/3
    R=N*nu+N*lam/2+N*dl/2; ng=0; ns=N
    def st(i): return 0 if mate[i]<0 else (1 if typ[i]!=typ[mate[i]] else 2)
    cnt=np.array([N,0,0])
    while t<H:
        d=r.exponential(1/R); 
        if t>T0: acc+=cnt*d
        t+=d; u=r.uniform(0,R); i=int(r.integers(N))
        def sep(i):
            j=mate[i]; cnt[st(i)]-=2; cnt[0]+=2; mate[i]=mate[j]=-1
        if u<N*nu:
            old=st(i); typ[i]^=1; new=st(i)
            if old: cnt[old]-=2; cnt[new]+=2
        elif u<N*(nu+dl/2):
            if mate[i]>=0: sep(i)
        else:
            j=int(r.integers(N))
            if i==j or mate[i]==j: continue
            a,b=st(i),st(j)
            if a==1 or b==1: continue
            opp=typ[i]!=typ[j]
            if (a==0 and b==0 and (opp or A)) or (opp and W):
                for k in(i,j):
                    if mate[k]>=0: sep(k)
                mate[i]=j; mate[j]=i; cnt[0]-=2; cnt[st(i)]+=2; links+=t>T0
    m=acc/acc.sum(); return m,m[1]/2-f*links/(N*(t-T0))
if __name__=="__main__":
    r0=.01
    for A,W in POL:
        x,V,w=outcome(A,W,.5,4.,.1,.3,r0); m,z=simulate(A,W,.5,4.,.1,.3); print(f"check A={A} W={W}: shares formula {np.round(x,3)} simulation {np.round(m,3)} | gain per plant {w:.4f} {z:.4f}")
    r=np.random.default_rng(2); S=[]
    for _ in range(3000):
        nu,lam,dl=np.exp(r.uniform(np.log([.05,.5,.01]),np.log([2.,50.,.3]))); fm=1/(2*nu+dl); f=r.uniform(0,3)*fm            # f in units of the length of a good spell
        best=max(outcome(A,W,nu,lam,dl,f,r0)[2] for A,W in POL); best=max(best,0)
        S.append((f/fm,nu,lam,dl,best,max(outcome(A,1,nu,lam,dl,f,r0)[2] for A in(0,1)),max(outcome(A,0,nu,lam,dl,f,r0)[2] for A in(0,1)),equilibria(nu,lam,dl,f,r0,"free"),equilibria(nu,lam,dl,f,r0,"pay")))
    for lo,hi in((0,.25),(.25,.5),(.5,1),(1,2),(2,3)):
        X=[s for s in S if lo<=s[0]<hi and s[4]>1e-6]; line=[f"f in {lo}-{hi} good spells ({len(X)}):"]
        for name,k in(("free",7),("pay",8)):
            E=[s for s in X if s[k]]; ex=[s for s in E if min(s[k],key=lambda e:e[2])[1]==1 and s[6]>s[5]+1e-9]; few=[s for s in E if max(e[1] for e in s[k])==0 and s[5]>s[6]+1e-9]
            L=[1-min(e[2] for e in s[k])/s[4] for s in E]; line.append(f"{name}: equilibrium {len(E)/len(X):.2f}, several {np.mean([len(s[k])>1 for s in E]) if E else 0:.2f}, too much switching {len(ex)/max(len(E),1):.2f}, too little {len(few)/max(len(E),1):.2f}, gain lost median {100*np.median(L) if L else 0:.1f}% 90th {100*np.quantile(L,.9) if L else 0:.1f}%")
        print(" | ".join(line))
