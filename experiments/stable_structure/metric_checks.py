"""Checks for the metric theorem in theory/price_of_stability.tex: the stability lemma, the bounds used step by step in the proof, and the whole construction, exhaustive over groups.  usage: metric_checks.py CASES SEED"""
import sys, time
import numpy as np
from scipy.optimize import linprog
t0=time.time(); N=int(sys.argv[1]); r=np.random.default_rng(int(sys.argv[2]))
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
    def lemma(S,m,j):
        """the condition of the stability lemma for group m at site j"""
        B=bits(m); n=len(B); ph=S.g*n*(n-1)/2
        if n<2: return True
        x=np.cumsum(np.sort(S.d[B,j])[::-1])[:-1]; t=np.arange(1,n)
        return S.f[j]>=ph*(1-1e-12) and all(((S.f[l]>=2*x+ph-1e-12)|(S.f[l]+t*S.h[j,l]>=2*x+t/n*(S.f[j]+ph)-1e-12)).all() for l in range(len(S.f)) if l!=j)
    def psi(S,m,j): return 14*S.f[j]+4*S.M[m]@S.d[:,j]+14*S.phi[m]+14*S.V[m] if m else 0.
    def split(S,m,j,st):
        """the construction in the proof; S.err counts every inequality of the proof that fails"""
        out=[]; e=lambda a,b:a>b*(1+1e-9)+1e-12
        while m:
            k=min(range(len(S.f)),key=lambda l:S.psi(m,l)); st["change of site"]+=k!=j and S.psi(m,k)<S.psi(m,j)-1e-12; j=k; d=S.d[:,j]; z=int(S.z[m]); a,b,v,F=S.M[m]@d,S.phi[m],S.V[m],S.f[j]
            if z==1: out.append(m); break
            if F<=3*a+13*b+6*v:
                w=S.M@(4*d+14*b/z+7*v*S.s/(S.M[m]@S.s)); u=m; q=(np.inf,0); S.err+=e(S.c[m],w[m])
                while u:
                    if w[u]>0: q=min(q,(S.c[u]/w[u],u))
                    u=(u-1)&m
                T=q[1] or m; S.err+=e(S.c[T],S.psi(m,j)-(S.psi(m^T,j) if m^T else 14*F)); out.append(T); m^=T; st["greedy"]+=1; continue
            a,b,v,f=a/F,b/F,v/F,S.f/F; y=z*S.h[j]; ch=[l for l in range(len(f)) if l!=j and f[l]<2*a+b]; S.err+=any(e(3.5*(1-f[l]),y[l]) for l in range(len(f)) if l!=j)
            if not ch: S.err+=not S.lemma(m,j); out.append(m); st["whole"]+=1; break
            l=min(ch,key=lambda l:y[l]/(1-f[l])); ka=y[l]/(1-f[l]); rho=3*ka/14; A=sum(1<<i for i in bits(m) if z*d[i]/F>rho); U=m^A; mu=S.z[A]/z; S.err+=U==0 or e(mu,4/3*a) or e((1+b)/(1-mu),1.8) or not S.lemma(U,j); out.append(U)
            if A: S.err+=e(S.c[U]+S.psi(A,l),S.psi(m,j)); st["split"]+=1; st["max mu"]=max(st["max mu"],mu)
            else: st["whole, cheap site far"]+=1
            m=A; j=l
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
    """n firms, m sites; the site cost of each site is pushed to the edge of the condition of the lemma for the group of all firms and site 0"""
    P=r.random((n,2))*r.choice([.05,.3,1])*r.random((n,1))**r.choice([0,3,8]); g=r.choice([0,1,5])*r.random()/n; s=r.random(n)**3+1e-6; K=r.choice([0,0,1])*r.random(); d=np.sqrt((P**2).sum(1)); D=d.sum(); ph=g*n*(n-1)/2
    f=[max(ph,(2*D+ph)*r.choice([.1,.5,1,2])*r.random())]; Q=[[0,0]]; x=np.cumsum(np.sort(d)[::-1])[:-1]; t=np.arange(1,n)
    for _ in range(m-1):
        a=r.random()*6.3; q=np.array([np.cos(a),np.sin(a)])*r.choice([1,2,4])*r.random()*max(2*d.max(),(f[0]+ph)/n); Q.append(P[r.integers(n)] if r.random()<.2 else q); h=np.sqrt((np.array(Q[-1])**2).sum()); f.append(max(0,np.minimum(2*x+ph,2*x+t/n*(f[0]+ph)-t*h).max())*r.choice([1,1,1.3]))
    return I(P,np.array(Q,float),np.array(f),s,K,g)
def staged(n,m):
    """firms close to a dear site, cheaper sites at distances around the border between change of site and split"""
    F=1.; P=r.normal(size=(n,2)); P*=(.33*r.random()**.3/np.sqrt((P**2).sum(1)).sum())
    if r.random()<.7: P*=.2; P[0]*=.33*r.random()**.3/max(np.sqrt((P[0]**2).sum()),1e-9)
    f=F*r.random(m)*r.choice([0,.1,.7],m); f[0]=F; a=r.random(m)*6.3; h=3.5*(1-f)/n*r.choice([.7,1,1.05,1.3]); Q=(np.c_[np.cos(a),np.sin(a)].T*h*(1+r.random(m)*r.choice([0,1]))).T; Q[0]=0
    return I(P,Q,f,r.random(n)**3+1e-6,.1*r.random()*r.choice([0,1]),r.choice([0,.1])*r.random()/n/n)
bad=dict(steps=0,lemma=0,groups=0,partition=0,ratio=0); cnt=dict(lemma=0,groups=0); st=dict.fromkeys(["change of site","greedy","whole","whole, cheap site far","split","max mu"],0); top=1.; opt=1.; loose=0
for rep in range(N):
    n=int(r.integers(3,8)); m=int(r.integers(2,7)); full=(1<<n)-1; bits_ok=lambda G,o:min(o)>0 and sum(o)==full and np.bitwise_or.reduce(o)==full
    G=tight(n,m); hold=G.lemma(full,0); cnt["lemma"]+=hold; bad["lemma"]+=hold and not G.stable(full); H=I.__new__(I); H.__dict__.update(G.__dict__)
    H.c=(np.arange(1<<n)>0)*((G.M@G.d+.8*G.f).min(1)+G.phi+G.V); loose+=bool(hold and not H.stable(full))
    if rep%2: G=staged(n,m); j=0
    else: G=I(r.random((n,2)),r.random((m,2))*r.choice([.1,1,3]),r.random(m)*r.choice([.01,.3,3],m),r.random(n)**3+1e-6,r.choice([0,.1,1])*r.random(),r.choice([0,.01,.1,.5])*r.random()); j=int(G.site[full])
    O=G.split(full,j,st); cnt["groups"]+=len(O); bad["groups"]+=sum(not G.stable(u) for u in O); bad["steps"]+=G.err; bad["partition"]+=not bits_ok(G,O); start=G.M[full]@G.d[:,j]+G.f[j]+G.phi[full]+G.V[full]
    x=sum(G.c[u] for u in O); bad["ratio"]+=bool(x>14*start*(1+1e-9)); top=max(top,x/start)
    if rep%4==0: ok=[u>0 and G.stable(u) for u in range(1<<n)]; opt=max(opt,best(G.c,n,ok)/best(G.c,n))
print(f"seed {sys.argv[2]}: {N} rounds; violations {bad} out of {cnt}; lemma groups that become unstable when all site costs drop by 20%: {loose}; steps used and largest step ratios {({k:round(float(v),3) for k,v in st.items()})}; largest cost of the construction / cost of one group at the starting site {top:.3f}; largest price of stability {opt:.4f}; {time.time()-t0:.0f}s")
