"""Many identical plants. Part 1: does the empty core survive as n grows?  Part 2: a stationary mean-field model of finding, keeping and losing a partner.
Part 2 model: each plant fixes its stock q. Flow cost alone c1(q)=h q+b E(D-q)^+, of a pair c2(Q)=h Q+b E(D1+D2-Q)^+ plus link cost f.
A single plant meets a partner at rate lam, pairs break at rate dl, gains are split equally given outside options (Nash), no discounting (r->0)."""
import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq
def loss(t,m,s): z=(t-m)/s; return s*(norm.pdf(z)-z*norm.sf(z))
class M:
    def __init__(S,h,cv,rho=0.,mu=10.,b=1.): S.h,S.b,S.mu,S.s1,S.s2=h,b,mu,cv*mu,cv*mu*np.sqrt(2*(1+rho))
    def c1(S,q): return S.h*q+S.b*loss(q,S.mu,S.s1)
    def c2(S,Q): return S.h*Q+S.b*loss(Q,2*S.mu,S.s2)
    def d1(S,q): return S.h-S.b*norm.sf((q-S.mu)/S.s1)
    def d2(S,Q): return S.h-S.b*norm.sf((Q-2*S.mu)/S.s2)
    def solve(S,w): return brentq(lambda q:S.d1(q)+w*S.d2(2*q),-50,150)
    def avg(S,q,k): return (S.c1(q)+k*S.c2(2*q)/2)/(1+k)              # k=lam/dl, share paired k/(1+k); link cost adds a constant
def value_iteration_check(m,lam,dl,r=1e-4,f=.1):
    """independent check of the private first-order condition: best reply to qbar computed from the four value equations"""
    def U(q,qb):
        # unknowns U,Ub,S ; r U=-c1(q)+lam S/2 ; r Ub=-c1(qb)+lam Sb/2 ; Sb from the symmetric pair ; r J=-c2(q+qb)-f-dl S ; S=J-U-Ub
        Sb,Ub=np.linalg.solve([[r+dl,2*r],[-lam/2,r]],[-m.c2(2*qb)-f,-m.c1(qb)])
        S,u=np.linalg.solve([[r+dl,r],[-lam/2,r]],[-m.c2(q+qb)-f-r*Ub,-m.c1(q)]); return r*u
    qb=m.mu
    for _ in range(200):
        g=np.linspace(qb-3,qb+3,601); qn=g[np.argmax([U(q,qb) for q in g])]
        if abs(qn-qb)<.006: break
        qb=.5*(qb+qn)
    return qb
if __name__=="__main__":
    print("Part 1. Symmetric example, least money per plant needed to fill the core, at the worst f=1/n: ",{n:round((1/(2*n))/n,5) if n%2 else 0. for n in(3,4,5,9,21,101)},"(relative to the total gain: 1/(n-1) for odd n)")
    m=M(.1,.3)
    for lam in(.5,2.,8.): print(f"Part 2 check lam/dl={lam}: formula {m.solve(lam/2):.3f}, best-reply computation {value_iteration_check(m,lam,1.):.3f}")
    ks=np.geomspace(.01,1000,400); print("  h/b  cv  corr | stock alone, in a pair | worst lam/dl | stock eq, best | cost above best % | saving from pairing at that point %")
    for h in(.02,.1,.3,.5,.7):
        for cv in(.3,.6):
            for rho in(0.,.5):
                m=M(h,cv,rho); L=[]
                for k in ks: q,o=m.solve(k/2),m.solve(k); L.append((m.avg(q,k)/m.avg(o,k)-1,k,q,o))
                l,k,q,o=max(L); a=m.c1(m.solve(0)); print(f"  {h:.2f} {cv:.1f} {rho:.1f} | {m.solve(0):6.2f} {m.solve(1e9):6.2f} | {k:6.2f} | {q:6.2f} {o:6.2f} | {100*l:7.3f} | {100*(1-m.avg(o,k)/a):6.2f}")
