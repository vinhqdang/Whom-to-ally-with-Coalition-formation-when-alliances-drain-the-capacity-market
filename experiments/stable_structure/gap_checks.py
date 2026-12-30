"""Checks of the lower bounds that come from covering problems, and of the statements on small parts and on deviations by any set.
usage: gap_checks.py
1 set covering: random small instances, exact price of stability against tau/(tau*+eps)
2 metric distances: nonzero vectors of F_2^k, sets {x: a.x=1}, site cost f, one further site at distance 1 from every firm
3 random sets with metric distances: the limit 1.463
4 size of small parts: F=0, equal firms and one firm with a very large variance
5 three firms: internal stability is free, no partition resists all deviations
6 one site, K=0: Proposition worth is an equivalence
7 price of stability at most (1-sigma)*H_h on random games, and equal to (1-s)*tau/tau* in covering games built for a prescribed sigma=s"""
import numpy as np, itertools
from math import comb
from scipy.optimize import linprog, brentq
from numba import njit
def core(c,m):
    """is the core of the game restricted to the bit set m nonempty?"""
    q=[i for i in range(20) if m>>i&1]; k=len(q)
    if k==1: return True
    B=((np.arange(1,1<<k)[:,None]>>np.arange(k))&1).astype(float); M=(B@(1<<np.array(q))).astype(int); r=linprog(-np.ones(k),A_ub=B,b_ub=c[M],bounds=(None,None),method="highs"); return -r.fun>=c[m]*(1-1e-9)
@njit
def best(c,ok,n):
    f=np.full(1<<n,1e18); f[0]=0
    for M in range(1,1<<n):
        low=M&-M; q=M
        while q:
            if q&low and ok[q] and c[q]+f[M^q]<f[M]: f[M]=c[q]+f[M^q]
            q=(q-1)&M
    return f[-1]
def pos(c,n,lazy=True):
    """exact price of stability; groups are tested only when they are used"""
    ok=np.ones(1<<n,bool); C=best(c,ok,n); ok=np.array([m>0 and core(c,m) for m in range(1<<n)]); return best(c,ok,n)/C,ok
def game(D,f): # D firms x sites
    n=len(D); B=((np.arange(1<<n)[:,None]>>np.arange(n))&1).astype(float); c=(B@D+f).min(1); c[0]=0; return c
r=np.random.default_rng(1); num=bad=0; top=0; lin=0
while num<60:
    n=int(r.integers(4,8)); m=int(r.integers(4,9)); A=(r.random((n,m))<.5); A[:,0]|=~A.any(1)
    ts=linprog(np.ones(m),A_ub=-A.astype(float),b_ub=-np.ones(n),method="highs").fun; tau=next(k for k in range(1,m+1) if any(A[:,list(q)].any(1).all() for q in itertools.combinations(range(m),k)))
    if tau<=ts+1e-6: continue
    e=(tau-ts)*r.uniform(.05,.9); D=np.c_[np.where(A,0,ts+e+1),np.zeros(n)]; c=game(D,np.r_[np.ones(m),ts+e]); p,_=pos(c,n); L=linprog(c[1:],A_eq=((np.arange(1,1<<n)[:,None]>>np.arange(n))&1).T,b_eq=np.ones(n),method="highs").fun; lin+=abs(L-ts)>1e-7; num+=1; bad+=abs(p-tau/(ts+e))>1e-7; top=max(top,p)
print(f"1 set covering: {num} instances, {bad} differ from tau/(tau*+eps), largest {top:.4f}; linear bound differs from tau* in {lin}")
def vec(k,f,eps):
    X=range(1,1<<k); A=np.array([[bin(x&a).count("1")%2 for a in X] for x in X]); n=len(A); ts=n/2**(k-1); return A,n,np.c_[np.where(A,1,3),np.ones(n)],np.r_[np.full(n,f),ts*f+eps]
A,n,D,f=vec(3,2.,1e-3); p,_=pos(game(D,f),n); print(f"2 metric, 7 firms, f=2: exact price of stability {p:.4f}; formula {13/(10.5+1e-3):.4f}")
for k,F in ((4,4.),(5,8.),(6,16.),(10,256.)):
    n=2**k-1; un=[2**(k-r_)-1 for r_ in range(1,k+1)]; print(f"  {n} firms, f={F:g}: lower bound {min(n+2*u+(q+1)*F for q,u in enumerate(un))/(n+n/2**(k-1)*F):.4f}")
A,n,D,f=vec(4,4.,1e-3); c=game(D,f); t=c.copy(); t[[m for m in range(1,1<<n) if D[[i for i in range(n) if m>>i&1],-1].sum()+f[-1]<=c[m]+1e-12]]=1e9 # groups that use the further site are unstable by the fractional division
a=best(c,np.ones(1<<n,bool),n); b=best(t,np.ones(1<<n,bool),n); print(f"  15 firms, 16 sites: cheapest {a:.4f}, cheapest without groups at the further site {b:.4f}, ratio {b/a:.4f}")
g=brentq(lambda x:x-1-2*np.exp(-x),1,2); x=g-1; print(f"3 solution of y=1+2exp(-y): {g:.5f}")
for p in (.3,.1,.03,.01,.001): print(f"  p={p}: {min(1+2*(1-p)**q+q*p*x for q in range(1,int(5/p)))/(1+x):.5f}")
print("4 size of parts")
for k in (30,100,1000):
    t=np.arange(1,k); ratio=(np.sqrt(t)*(k-t)).max(); s=np.arange(1,k); A_=ratio/np.sqrt(s)+(s-1)/2; m=next(m for m in s if A_[m-1]>A_[:m].min()+1e-12); print(f"  k={k}: smallest unstable part {m}, m/k={m/k:.4f}, limit {(4/27)**(1/3):.4f}")
k=12; t=np.arange(1,k); K=(np.sqrt(t)*(k-t)).max(); s=np.r_[np.ones(k-1),1e12]; B=((np.arange(1<<k)[:,None]>>np.arange(k))&1).astype(float); z=B.sum(1); c=K*np.sqrt(B@s)+z*(z-1)/2; C=best(c,np.ones(1<<k,bool),k); U=[m for m in range(1,k) if not core(c,(1<<m)-1)]; print(f"  k=12 exact: all together cheapest {abs(C-c[-1])<1e-4}, unstable sizes among equal firms {U}")
c=np.array([0,1,1,1.75,1,1.75,1.75,3.25]); p,_=pos(c,3); L=linprog(c[1:],A_eq=((np.arange(1,8)[:,None]>>np.arange(3))&1).T,b_eq=np.ones(3)).fun; print(f"5 three firms: price of stability {p}, linear bound {L}, cheapest {best(c,np.ones(8,bool),3)}")
w=0
for n in range(3,9):
    for F in np.r_[np.arange(.5,comb(n,2)+2,.5)+.01]:
        co=lambda k:F+k*(k-1)/2
        sub=all(co(a+b)<co(a)+co(b) for a in range(1,n) for b in range(1,n-a+1)); emp=co(n)/n>min(co(k)/k for k in range(1,n)); w+=(sub and emp)!=(n*n//4<F<comb(n,2))
print("6 equivalence, mismatches:",w)
H=lambda k:sum(1/i for i in range(1,k+1))
def lp(c,n):
    """linear bound and size of the largest group in an optimal fractional partition"""
    B=((np.arange(1,1<<n)[:,None]>>np.arange(n))&1); q=linprog(c[1:],A_eq=B.T,b_eq=np.ones(n),method="highs"); return q.fun,int(B[q.x>1e-9].sum(1).max())
r=np.random.default_rng(7); num=viol=pos_=0; near=0
while num<600:
    n=int(r.integers(3,8)); kind=num%3
    if kind==0: m=int(r.integers(1,7)); c=game(r.random((n,m))*r.choice([.1,1,3]),r.random(m)*r.choice([.3,1,3])); z=np.array([bin(q).count("1") for q in range(1<<n)]); c=c+r.random()*r.choice([0,.1,.5])*z*(z-1)/2
    elif kind==1: m=int(r.integers(3,9)); A=r.random((n,m))<.5; c=game(np.c_[np.where(A,0,9.),np.zeros(n)],np.r_[r.uniform(.8,1.2,m),r.uniform(1,3)])
    else: c=np.r_[0,r.random((1<<n)-1)]*r.choice([.2,1])+np.array([bin(q).count("1")>0 for q in range(1<<n)]); c=np.array([max(c[t] for t in range(q+1) if t&q==t) for q in range(1<<n)])  # arbitrary nondecreasing costs
    p,_=pos(c,n); L,h=lp(c,n); C=best(c,np.ones(1<<n,bool),n); b=L/C*H(h); num+=1; viol+=p>b*(1+1e-8); pos_+=L<C*(1-1e-7); near=max(near,p/b if L<C*(1-1e-7) else 0)
print(f"7 bound (1-sigma)*H_h: {num} random games, {viol} violations, {pos_} with sigma>0, among these the largest price of stability divided by the bound is {near:.4f}")
num=bad=0
while num<60:
    n=int(r.integers(4,8)); m=int(r.integers(4,9)); A=r.random((n,m))<.5; A[:,0]|=~A.any(1)
    ts=linprog(np.ones(m),A_ub=-A.astype(float),b_ub=-np.ones(n),method="highs").fun; tau=next(k for k in range(1,m+1) if any(A[:,list(q)].any(1).all() for q in itertools.combinations(range(m),k)))
    if tau<=ts+1e-6: continue
    s=(1-ts/tau)*r.uniform(.05,.95); e=s/(1-s)*ts; c=game(np.c_[np.where(A,0,ts+e+1),np.zeros(n)],np.r_[np.ones(m),ts+e]); p,_=pos(c,n); L,_=lp(c,n); C=best(c,np.ones(1<<n,bool),n); num+=1; bad+=abs(1-L/C-s)>1e-7 or abs(p-(1-s)*tau/ts)>1e-7
print(f"  prescribed sigma: {num} covering games, {bad} differ from sigma=s or from (1-s)*tau/tau*")
