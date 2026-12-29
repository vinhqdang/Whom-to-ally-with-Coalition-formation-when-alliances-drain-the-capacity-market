"""Checks for the metric theorem in theory/price_of_stability.tex: the stability lemma, the bounds used step by step in the proof, and the whole construction, exhaustive over groups.  usage: metric_checks.py CASES SEED"""
import sys, time
import numpy as np
from scipy.optimize import linprog
t0=time.time(); N=int(sys.argv[1]); r=np.random.default_rng(int(sys.argv[2])); W=(.7,.2,.1)
bits=lambda m:[i for i in range(m.bit_length()) if m>>i&1]
class I:
    def __init__(S,P,Q,f,s,K,g):
        """firms P, sites Q in the plane"""
        S.err=0; S.n=len(P); S.d=np.sqrt(((P[:,None]-Q[None])**2).sum(2)); S.h=np.sqrt(((Q[:,None]-Q[None])**2).sum(2)); S.f=f; S.s=s; S.K=K; S.g=g; n=S.n
        S.M=((np.arange(1<<n)[:,None]>>np.arange(n))&1).astype(float); S.z=S.M.sum(1); S.phi=g*S.z*(S.z-1)/2; S.V=K*np.sqrt(S.M@s); a=S.M@S.d+f; S.site=a.argmin(1); S.c=a.min(1)+S.phi+S.V; S.c[0]=0
    def stable(S,m):
        B=bits(m)
        if len(B)<2: return True
        T=[]; u=(m-1)&m
        while u: T.append(u); u=(u-1)&m
        q=linprog(-np.ones(len(B)),A_ub=S.M[np.ix_(T,B)],b_ub=S.c[T],bounds=(None,None),method="highs"); return -q.fun>=S.c[m]*(1-1e-8)-1e-9
    def split(S,m,j,st):
        """the construction in the proof, from group m served by site j"""
        out=[]; X=None; P,Q=50/7,6*10**.5
        while m:
            d=S.d[:,j]; q=lambda u:(S.M[u]@d,S.phi[u],S.V[u]); D,ph,V=q(m); w0=(D,ph,V); g0=len(out); G_=P*D+15*ph+Q*V; w=sum(a*x for a,x in zip(W,(d/D if D>0 else 0*d,np.ones(S.n)/S.z[m],S.s/(S.M[m]@S.s)))); ww=S.M@w
            while m and S.f[j]<np.dot((4,2,2),q(m)):
                u=m; b=(np.inf,0)
                while u: b=min(b,(S.c[u]/ww[u],u)); u=(u-1)&m
                out.append(b[1]); m^=b[1]; st["greedy"]+=1
            gr=sum(S.c[u] for u in out[g0:]); st["max greedy/G"]=max(st["max greedy/G"],gr/G_ if G_>1e-12 else 0); S.err+=gr>G_*(1+1e-9)+1e-12
            if X is not None and X[1]>0: x=(X[0]+G_)/X[1]; st["max X/F"]=max(st["max X/F"],x); S.err+=x>31
            if not m: break
            F=S.f[j]; ch=np.flatnonzero(S.f<F/2)
            if F==0 or len(ch)==0: S.err+=S.c[m]>1.5*F*(1+1e-9)+1e-12; out.append(m); st["whole"]+=1; break
            k=ch[S.h[j][ch].argmin()]; h=S.h[j][k]
            if S.z[m]*h<=3*F: st["move all"]+=1; X=(0,F)
            else:
                A=sum(1<<i for i in bits(m) if d[i]>=h/5); S.err+=(m==A) or S.c[m^A]>1.5*F*(1+1e-9)+1e-12; out.append(m^A); m=A; X=(S.c[out[-1]],F); st["part stays"]+=1
            j=k
        return out
def best(c,n,ok=None):
    f=np.full(1<<n,np.inf); f[0]=0
    for M in range(1,1<<n):
        low=M&-M; s=M
        while s:
            if s&low and (ok is None or ok[s]): f[M]=min(f[M],c[s]+f[M^s])
            s=(s-1)&M
    return f[-1]
def tight(n,m):
    """n firms, m sites; each site is pushed to the edge of condition (a) or (b) of the lemma for the group of all firms and site 0"""
    P=r.random((n,2))*r.choice([.05,.3,1])*r.random((n,1))**r.choice([0,3,8]); g=r.choice([0,1,5])*r.random()/n; s=r.random(n)**3+1e-6; K=r.choice([0,0,1])*r.random(); d=np.sqrt((P**2).sum(1)); D=d.sum(); ph=g*n*(n-1)/2
    e=2*D+ph; f=[e*r.choice([1,1,2])]; Q=[[0,0]]
    for _ in range(m-1):
        a=r.random()*6.3; u=np.array([np.cos(a),np.sin(a)])
        if r.random()<.6: f.append(e); Q.append(P[r.integers(n)] if r.random()<.5 else u*r.random()*2*d.max())
        else: f.append(r.choice([0,.3])*e*r.random()); Q.append(u*(2*d.max()+(f[0]+ph)/n))
    return I(P,np.array(Q,float),np.array(f),s,K,g)
def staged(n,m):
    """firms close to a dear site, cheaper sites at distances around the move / split border"""
    F=1.; h=3/n*r.choice([.3,.8,1.2,2]); P=r.normal(size=(n,2)); P*=(.24*r.random()/np.sqrt((P**2).sum(1)).sum()); 
    if r.random()<.6: P[0]*=.24*r.random()/max(np.sqrt((P[0]**2).sum()),1e-9)
    a=r.random(m)*6.3; Q=(np.c_[np.cos(a),np.sin(a)].T*h*(1+r.random(m))).T; Q[0]=0; f=F*r.random(m)*.6*r.random(m)**2; f[0]=F
    return I(P,Q,f,r.random(n)**3+1e-6,.1*r.random()*r.choice([0,1]),r.choice([0,.2])*r.random()/n/n)
bad=dict(steps=0,lemma=0,groups=0,partition=0,ratio=0); cnt=dict(lemma=0,groups=0); st=dict.fromkeys(["greedy","whole","move all","part stays","max greedy/G","max X/F"],0); top=1.; opt=1.; loose=0
for rep in range(N):
    n=int(r.integers(3,8)); m=int(r.integers(2,7)); full=(1<<n)-1; bits_ok=lambda G,o:min(o)>0 and sum(o)==full and np.bitwise_or.reduce(o)==full
    G=tight(n,m); cnt["lemma"]+=1; bad["lemma"]+=not G.stable(full); H=I.__new__(I); H.__dict__.update(G.__dict__)
    H.c=(np.arange(1<<n)>0)*((G.M@G.d+.8*G.f).min(1)+G.phi+G.V); loose+=not H.stable(full)
    if rep%2: G=staged(n,m); j=0
    else: G=I(r.random((n,2)),r.random((m,2))*r.choice([.1,1,3]),r.random(m)*r.choice([.01,.3,3],m),r.random(n)**3+1e-6,r.choice([0,.1,1])*r.random(),r.choice([0,.01,.1,.5])*r.random()); j=int(G.site[full])
    O=G.split(full,j,st); cnt["groups"]+=len(O); bad["groups"]+=sum(not G.stable(u) for u in O); bad["steps"]+=G.err; bad["partition"]+=not bits_ok(G,O); start=G.M[full]@G.d[:,j]+G.f[j]+G.phi[full]+G.V[full]
    x=sum(G.c[u] for u in O); bad["ratio"]+=bool(x>62*start*(1+1e-9)); top=max(top,x/start)
    if rep%4==0: ok=[u>0 and G.stable(u) for u in range(1<<n)]; opt=max(opt,best(G.c,n,ok)/best(G.c,n))
print(f"seed {sys.argv[2]}: {N} rounds; violations {bad} out of {cnt}; lemma groups that become unstable when all site costs drop by 20%: {loose}; steps used and largest step ratios {({k:round(float(v),3) for k,v in st.items()})}; largest cost of the construction / cost of one group at the starting site {top:.3f}; largest price of stability {opt:.4f}; {time.time()-t0:.0f}s")
