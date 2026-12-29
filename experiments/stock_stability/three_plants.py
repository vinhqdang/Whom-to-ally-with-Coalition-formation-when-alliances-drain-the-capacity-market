import numpy as np
from fractions import Fraction as Fr
def v(D,I):
    C=lambda T:np.maximum(D[:,T].sum(1)-sum(I[t] for t in T),0).mean()
    return {(i,j):C([i])+C([j])-C([i,j]) for i,j in((0,1),(0,2),(1,2))},C
D=np.array([[9,11,11],[11,9,11],[11,11,9]])
for I in([10,10,10],[9,11,10]): 
    w,C=v(D,I);print(I,{k:round(x,4) for k,x in w.items()},"alone",[round(C([i]),3) for i in range(3)],"C_AB",round(C([0,1]),3))
def study(kind,seed,n=20000):
    r=np.random.default_rng(seed);un=fx=intr=sysc=0;conv=0;amt=[]
    for _ in range(n):
        K=5
        mu=np.full(3,10) if kind=="sym" else r.integers(5,16,3)
        D=np.maximum(mu+r.integers(-5,6,(K,3)),0);I=list(mu)
        w,C=v(D,I);p=max(w,key=w.get);M=w[p];F=max(M,sum(w.values())/2)
        if F-M<1e-9: continue
        un+=1;a,b=p;c=3-a-b;S=I[a]+I[b];d=[]
        for x in range(S+1):
            J=I[:];J[a]=x;J[b]=S-x;w2,_=v(D,J);d.append(2*w2[p]-sum(w2.values()))
        d=np.array(d);assert (np.diff(d,2)>-1e-9).all() and d.max()<=max(d[0],d[-1])+1e-9
        ok=d>=-1e-9;fx+=ok.any()
        if ok.any(): amt.append(min(abs(x-I[a]) for x in np.where(ok)[0])/S)
    print(kind,"unstable at start %.3f; fixable by moving stock inside best pair %.3f; median share of pair stock moved %.2f"%(un/n,fx/un,np.median(amt)),un)
if __name__=="__main__":study("sym",1);study("het",2)
