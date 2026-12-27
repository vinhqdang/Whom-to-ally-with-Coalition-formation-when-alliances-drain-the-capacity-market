# Independent check: one period, two plants, private demand; smallest expected subsidy over ALL interim transfer rules (LP).
# Hours are fixed by reports; the plant then meets its true demand with its own overtime.
import numpy as np
from scipy.optimize import linprog
v,co,w,K=5.,15.,5.,100.
for N in (11,41,81):
    d=np.linspace(80,120,N); pr=np.full(N,1/N)
    V=v*d+co*np.maximum(d-K,0)
    def hrs(di,dj): # net hours received by i
        return min(max(di-K,0),max(K-dj,0))-min(max(dj-K,0),max(K-di,0))
    C=np.zeros((N,N)) # C[r,t]: expected cost, report r, true t
    for r in range(N):
        for t in range(N):
            C[r,t]=np.mean([v*d[t]+co*max(d[t]-K-hrs(d[r],x),0)+w*max(-hrs(d[r],x),0) for x in d])
    # does the efficient rule minimise total cost?  G = V+V-W
    W=np.array([[v*(a+b)+co*max(a-K-hrs(a,b),0)+co*max(b-K-hrs(b,a),0)+w*abs(hrs(a,b)) for b in d] for a in d])
    G=V[:,None]+V[None,:]-W; EG=G.mean(); m=2*G.mean(1).min()-EG
    A=[];b=[]
    for t in range(N):
        for r in range(N):
            if r!=t: # p[t]-C[t,t] >= p[r]-C[r,t]
                a=np.zeros(N);a[r]=1;a[t]=-1;A.append(a);b.append(C[r,t]-C[t,t])
        a=np.zeros(N);a[t]=-1;A.append(a);b.append(V[t]-C[t,t]) # -C+p >= -V
    s=linprog(2*pr,A_ub=np.array(A),b_ub=b,bounds=(None,None),method='highs')
    print(N,'E[G] %.2f margin %.2f -> formula says subsidy %.2f; true least subsidy %.2f'%(EG,m,-m,s.fun))
