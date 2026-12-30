"""Checks for the theorem on one site (price of stability at most 5/4 for arbitrary demands).  usage: onesite_checks.py CASES SEED
A: small groups, the sufficient condition (C) against the linear program for the core
B: larger groups that satisfy only the inequalities (I) used in the proof: the construction, its bounds, and stability of the parts by (C)
C: small games, exact cheapest partition, construction for every unstable group, stability by linear program
D: groups of up to 9 firms that satisfy (I) for every subset: random small parts H, and low and high firms at the largest failing size, by linear program"""
import sys, time, collections
import numpy as np
from scipy.optimize import linprog
N=int(sys.argv[1]); r=np.random.default_rng(int(sys.argv[2])); t0=time.time(); cnt=collections.Counter(); bad=collections.Counter(); top=collections.Counter()
phi=lambda t,g:g*t*(t-1)/2
def cost(s,F,g,K): return F+phi(len(s),g)+K*np.sqrt(np.sum(s))
def failing(s,F,g,K,tol=1e-9):
    """sizes t for which (C) fails; s sorted.  None: the condition cannot be used because phi(k)-F>V"""
    k=len(s); V=K*np.sqrt(s.sum()); a=phi(k,g)-F
    if a<=0 or k==1: return []
    if a>V*(1+1e-12): return None
    t=np.arange(1,k); l=np.sqrt(np.cumsum(s)[:-1]/s.sum()); d=a*(1-l*l)-V*l*(1-l)-phi(k-t,g); return t[d>tol*(F+phi(k,g)+V)].tolist()
def sure(s,F,g,K): return failing(s,F,g,K)==[]
def core(s,F,g,K):
    n=len(s)
    if n==1: return True
    B=((np.arange(1,(1<<n)-1)[:,None]>>np.arange(n))&1).astype(float); z=B.sum(1); q=linprog(-np.ones(n),A_ub=B,b_ub=F+phi(z,g)+K*np.sqrt(B@s),bounds=(None,None),method="highs"); return -q.fun>=cost(s,F,g,K)*(1-1e-8)
def check(k,x): cnt[k]+=1; bad[k]+=not x
def split(s,F,g,K):
    """the construction of the proof for a sorted group that need not be stable"""
    k=len(s); h=k//2; V=lambda q:K*np.sqrt(q.sum()); a=phi(k,g)-F
    if V(s[:h])+V(s[h:])<=1.25*V(s)+.75*a+1e-12: return "halves",[s[:h],s[h:]]
    f=failing(s,F,g,K); check("condition can be used in the second case",f is not None)
    v=V(s)
    if w0(s,v)>1.25*v+.75*a: check("a < 0.22 V and u > 0.29",a<.22*v and np.sqrt(s[:h].sum()/s.sum())>.29)
    if not f: return "stable",[s]
    t=max(f); check("failing size below k/2",t<h); return "low and high",[s[:t],s[t:]]
w0=lambda s,V:V/np.sqrt(s.sum())*(np.sqrt(s[:len(s)//2].sum())+np.sqrt(s[len(s)//2:].sum()))
def demands(n):
    c=r.integers(5)
    if c==0: return np.sort(r.random(n)**r.choice([1,4,12])+1e-9)
    if c==1: q=int(r.integers(1,n+1)); return np.sort(np.r_[np.full(q,10.**r.uniform(-6,0)),np.ones(n-q)])
    if c==2: return np.sort(np.r_[10.**r.uniform(0,4),r.random(n-1)+1e-9])
    if c==3: return np.sort(10.**r.uniform(-5,0,n))
    q=int(r.integers(1,max(2,n//2))); return np.sort(np.r_[r.random(q)*10.**r.uniform(-5,-1)+1e-9,r.uniform(.5,1.5,n-q)])
for rep in range(N):                                                                              # A
    n=int(r.integers(2,8)); s=demands(n); F=r.choice([0,1,1]); K=10.**r.uniform(-2,1.5)/np.sqrt(s.sum()); g=(F+K*np.sqrt(s.sum())*r.random()*r.choice([.3,1]))*r.uniform(1,1.3)*2/(n*(n-1))
    if sure(s,F,g,K): check("A condition (C) implies a nonempty core",core(s,F,g,K))
for rep in range(200*N):                                                                          # B
    k=int(r.integers(2,41)); s=demands(k); F=r.choice([0,1,1,1]); V=10.**r.uniform(-2,3); K=V/np.sqrt(s.sum()); t=np.arange(1,k); Vt=K*np.sqrt(np.cumsum(s)[:-1])
    g=((F+Vt+np.sqrt(np.maximum(V*V-Vt**2,0))-V)/(t*(k-t))).min()*r.choice([1,1,.97,.8,r.random()])      # no division into low and high firms is cheaper
    if phi(k,g)<=F: continue
    h=k//2; check("B lower half satisfies (C)",sure(s[:h],F,g,K)); check("B upper half satisfies (C)",sure(s[h:],F,g,K))
    w,P=split(s,F,g,K); cnt["B "+w]+=1
    if w!="stable":
        for q in P: check("B parts satisfy (C)",sure(q,F,g,K))
        x=sum(cost(q,F,g,K) for q in P)/cost(s,F,g,K); check("B cost at most 5/4",x<=1.25+1e-9); top["B "+w]=max(top["B "+w],x)
for rep in range(N//2):                                                                           # C
    n=int(r.integers(4,9)); s=demands(n); F=1.; V=10.**r.uniform(-2,2); K=V/np.sqrt(s.sum()); g=(1+V*r.random()*.8)*r.uniform(1,2)*2/(n*(n-1)); B=((np.arange(1<<n)[:,None]>>np.arange(n))&1)>0; z=B.sum(1); c=F+phi(z,g)+K*np.sqrt(B@s); f=np.full(1<<n,np.inf); f[0]=0; arg=np.zeros(1<<n,int)
    for M in range(1,1<<n):
        low=M&-M; q=M
        while q:
            if q&low and c[q]+f[M^q]<f[M]: f[M]=c[q]+f[M^q]; arg[M]=q
            q=(q-1)&M
    M=(1<<n)-1; tot=0
    while M:
        q=arg[M]; M^=q; S=s[B[q]]
        if core(S,F,g,K): tot+=cost(S,F,g,K); continue
        w,P=split(S,F,g,K); cnt["C "+w]+=1; check("C unstable group is divided",w!="stable"); tot+=sum(cost(p,F,g,K) for p in P)
        for p in P: check("C parts have a nonempty core",core(p,F,g,K))
    check("C total at most 5/4 of the cheapest",tot<=f[-1]*1.25+1e-9); top["C"]=max(top["C"],tot/f[-1])
for rep in range(N//2):                                                                           # D
    k=int(r.integers(4,10)); q=int(r.integers(1,k//2)) if k>=6 and r.random()<.7 else 0; s=np.sort(np.r_[10.**r.uniform(-7,-2,q),r.uniform(.5,1.5,k-q)]) if q else demands(k); F=r.choice([0,1]); V=10.**r.uniform(-1,3); K=V/np.sqrt(s.sum())
    B=((np.arange(1,(1<<k)-1)[:,None]>>np.arange(k))&1)>0; z=B.sum(1); g=((F+K*np.sqrt(B@s)+K*np.sqrt((~B)@s)-V)/(z*(k-z))).min()*r.choice([1,1,.9])
    m=int(r.integers(1,(k+1)//2+1)); check("D small part H has a nonempty core",core(np.sort(r.choice(s,m,replace=False)),F,g,K))
    f=failing(s,F,g,K)
    if f and max(f)<k//2 and w0(s,V)>1.25*V+.75*(phi(k,g)-F):
        t=max(f); check("D low and high firms have nonempty cores",core(s[:t],F,g,K) and core(s[t:],F,g,K))
print(f"seed {sys.argv[2]}, {N} cases, {time.time()-t0:.0f}s"); [print(f"  {k}: {cnt[k]}"+(f", violations {bad[k]}" if k in bad else "")) for k in sorted(cnt)]; print("  largest ratios",{k:round(float(v),4) for k,v in top.items()})
