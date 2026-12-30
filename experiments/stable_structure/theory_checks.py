"""Numerical checks of the statements in theory/price_of_stability.tex (exhaustive over groups and partitions, small n)."""
import itertools, time, sys
import numpy as np
from scipy.optimize import linprog
t0=time.time(); r=np.random.default_rng(7)
def bits(m): return [i for i in range(m.bit_length()) if m>>i&1]
def core(c,m):
    """is the core of the cost game c restricted to m nonempty?  max x(m) s.t. x(T)<=c(T)"""
    B=bits(m)
    if len(B)==1: return True
    T=[]; s=(m-1)&m
    while s: T.append(s); s=(s-1)&m
    A=np.array([[s>>i&1 for i in B] for s in T]); q=linprog(-np.ones(len(B)),A_ub=A,b_ub=[c[s] for s in T],bounds=(None,None),method="highs"); return q.status==3 or -q.fun>=c[m]*(1-1e-9)
def best(c,n,ok=None):
    f=np.full(1<<n,np.inf); f[0]=0
    for M in range(1,1<<n):
        low=M&-M; s=M
        while s:
            if s&low and (ok is None or ok[s]): f[M]=min(f[M],c[s]+f[M^s])
            s=(s-1)&M
    return f[-1]
def greedy(c,w,M,stop=lambda m:False):
    """repeat: take the group with the least cost per unit weight"""
    P=[]
    while M:
        if stop(M): P.append(M); break
        s=M; b=(np.inf,0)
        while s: b=min(b,(c[s]/w[s],s)); s=(s-1)&M
        P.append(b[1]); M^=b[1]
    return P
def peel(c,n,d,phi,s,K,be,ga,de,stop):
    """remove groups by Lemma peel, new weights in every step; also checks that each group costs at most the decrease of Phi"""
    P=[]; e=True; M=(1<<n)-1; Phi=lambda S:be*d[S].sum()+ga*phi(len(S))+de*K*np.sqrt(s[S].sum())
    while M:
        if stop(M): P.append(M); break
        S=bits(M); w=be*d+ga*phi(len(S))/len(S)+de/2*K*np.sqrt(s[S].sum())*s/s[S].sum(); b=(np.inf,0); u=M; e&=c[M]<=w[S].sum()+1e-9
        while u:
            x=w[bits(u)].sum()
            if x>0: b=min(b,(c[u]/x,u))
            u=(u-1)&M
        T=b[1] or M; P.append(T); M^=T; e&=c[T]<=Phi(S)-Phi(bits(M))+1e-9
    return P,e
def table(n,f): c=np.zeros(1<<n); c[1:]=[f(bits(m)) for m in range(1,1<<n)]; return c
bad=dict.fromkeys(["A greedy stable, H bound","B group stable if phi<=F","B' iff when K=0","C core problem agrees with size<=k*","C running minimum of A iff size<=k*","C ratio<=5/4","D greedy groups at one site, ratio<=2","E no site cost ratio<=2"],0); cnt=dict(bad); top=dict(A=1.,C=1.,D=1.,Dopt=1.,E=1.)
def check(k,b): cnt[k]+=1; bad[k]+=not b
H=lambda k:sum(1/i for i in range(1,k+1)); H_=lambda P,c:sum(c[p] for p in P)
for rep in range(int(sys.argv[1])):
    n=int(r.integers(3,7)); q=[len(bits(m)) for m in range(1<<n)]
    # A: arbitrary increasing cost
    u=r.random(1<<n)*r.choice([.2,1,3]); c=np.zeros(1<<n)
    for m in range(1,1<<n): c[m]=max(u[m]*q[m]**r.random(),max(c[m^(1<<i)] for i in bits(m)))
    P=greedy(c,q,(1<<n)-1); o=best(c,n); mm=next(k for k in range(1,n+1) if best(c,n,[0<z<=k for z in q])<=o*(1+1e-12)); check("A greedy stable, H bound",all(core(c,p) for p in P) and H_(P,c)<=H(mm)*o+1e-9); top["A"]=max(top["A"],H_(P,c)/o)
    # one site
    F=r.choice([0,1,1,3])*r.random(); K=r.choice([0,1,1])*r.random(); s=r.random(n)**r.choice([1,4,8])+1e-6; g=r.random()**2*r.choice([.3,1,2]); d=r.random(n)
    phi=lambda k:g*k*(k-1)/2; c=table(n,lambda S:F+K*np.sqrt(s[S].sum())+phi(len(S))); C=table(n,lambda S:c[sum(1<<i for i in S)]+d[S].sum()); ok=[m>0 and core(C,m) for m in range(1<<n)]
    for m in range(1,1<<n):
        if phi(q[m])<=F: check("B group stable if phi<=F",ok[m])
        if K==0 and abs(phi(q[m])-F)>1e-6: check("B' iff when K=0",ok[m]==(phi(q[m])<=F or q[m]==1))
    # D: Lemma peel at one site; the manuscript has the sharper bound 5/4, checked in onesite_checks.py
    P,e=peel(c,n,np.zeros(n),phi,s,K,0,2,2,lambda m:phi(q[m])<=F); check("D greedy groups at one site, ratio<=2",e and all(ok[p] for p in P) and H_(P,c)<=F+2*(c[-1]-F)+1e-9); top["D"]=max(top["D"],H_(P,c)/c[-1])
    o=best(c,n); top["Dopt"]=max(top["Dopt"],best(c,n,ok)/o if o>1e-9 else 1)
    # E: several sites, no site cost, arbitrary distances
    D=r.random((n,4))**r.choice([1,5])*2; C=table(n,lambda S:D[S].sum(0).min()+K*np.sqrt(s[S].sum())+phi(len(S))); j=D.sum(0).argmin()
    P,e=peel(C,n,D[:,j],phi,s,K,1,1,2,lambda m:False); check("E no site cost ratio<=2",e and all(core(C,p) for p in P) and H_(P,C)<=2*C[-1]+1e-9); top["E"]=max(top["E"],H_(P,C)/C[-1])
# C: identical firms
for rep in range(3000):
    F,a=r.random()*r.choice([0,1,5]),r.random()*r.choice([0,1,3]); g=r.random()**3+1e-4; N=60; k=np.arange(1,N+1); c=np.r_[0,F+a*np.sqrt(k)+g*k*(k-1)/2]; A=c[1:]/k; ks=int(np.flatnonzero(A<=A.min()*(1+1e-12))[-1])+1
    while ks>N//2: g*=2; c=np.r_[0,F+a*np.sqrt(k)+g*k*(k-1)/2]; A=c[1:]/k; ks=int(np.flatnonzero(A<=A.min()*(1+1e-12))[-1])+1
    if rep%10==0:
        for i in range(2,8): gap=A[i-1]-A[:i-1].min(); check("C core problem agrees with size<=k*",core([c[len(bits(m))] for m in range(1<<i)],(1<<i)-1)==(i<=ks) or abs(gap)<1e-6)
    st=np.r_[True,np.minimum.accumulate(A)>=A*(1-1e-12)]; check("C running minimum of A iff size<=k*",all(st[i]==(i<=ks) for i in range(1,N+1)))
    f=np.zeros(N+1); h=np.zeros(N+1)
    for n in range(1,N+1): f[n]=min(c[i]+f[n-i] for i in range(1,n+1)); h[n]=min(c[i]+h[n-i] for i in range(1,min(n,ks)+1))
    check("C ratio<=5/4",bool(np.all(h<=1.25*f+1e-9))); z=f>1e-9; top["C"]=max(top["C"],(h[z]/f[z]).max(initial=1.))
for k in bad: print(f"{k}: {cnt[k]} cases, {bad[k]} violations")
print("largest ratios seen:",{k:round(float(v),4) for k,v in top.items()})
def c1(k,n): g=2/(k*(k-1))*(1+1e-9); return 1+g*n*(n-1)/2
print("identical, F=1, K=0, n=k*+1:",[(k,round(min(c1(k,i)+c1(k,k-i) for i in range(1,k))/c1(k,k),4)) for k in(4,10,100,1000)],"limit 5/4")
# equal firms with another concave-like cost V: the bound 5/4 needs the square root
def other():
    n=21; V=lambda k:k**.5 if k<=4 else 5.25 if k==21 else (5*k)**.5/2; c=[0]+[3+V(k)+.01432*k*(k-1)/2 for k in range(1,n+1)]; ok=[k for k in range(1,n+1) if all(c[k]/k<=c[t]/t+1e-12 for t in range(1,k))]
    def dp(s,f):
        for m in range(1,n+1): f.append(min(c[k]+f[m-k] for k in s if k<=m))
        return f[n]
    a=dp(range(1,n+1),[0]); return f"21 equal firms, V not a square root: stable sizes 1..{max(ok)} ({len(ok)}), all together cheapest {abs(a-c[n])<1e-9}, price of stability {dp(ok,[0])/a:.4f}"
print(other())
# lower bound example: firms = nonzero 0-1 vectors of length k, site a serves x free if a.x is odd, one more site serves everybody at site cost 2
k=3; n=7; V=range(1,8); D=np.array([[0 if bin(a&x).count("1")%2 else 99 for a in V]+[0] for x in V]); f=np.r_[np.ones(7),2]; c=table(n,lambda S:(f+D[S].sum(0)).min()); ok=[m>0 and core(c,m) for m in range(1<<n)]
print("7 firms, 8 sites: cheapest",best(c,n),"cheapest stable",best(c,n,ok)); print(f"{time.time()-t0:.0f}s")
