import numpy as np
from three_plants import v
r=np.random.default_rng(5);un=fx=0;best=None
from collections import Counter
cnt=Counter()
for _ in range(30000):
    D=r.integers(0,21,(5,3));I=list(r.integers(3,18,3))
    w,C=v(D,I);p=max(w,key=w.get);M=w[p]
    if sum(w.values())/2-M<1e-9: continue
    un+=1;a,b=p;c=3-a-b;S=I[a]+I[b];ok=False
    for x in range(S+1):
        J=I[:];J[a]=x;J[b]=S-x;w2,_=v(D,J)
        if 2*w2[p]-sum(w2.values())>=-1e-9: ok=True;break
    fx+=ok
    q=I[c]/D[:,c].mean();k="C stock/mean demand "+("<0.8" if q<.8 else "0.8-1.2" if q<1.2 else ">1.2")
    cnt[k,ok]+=1
print("random stock: unstable",un/30000,"fixable",fx/un);print(sorted(cnt.items()))
# hand example: C rich
D=np.array([[14,4,0],[4,14,0],[14,14,0],[4,4,0]]);I=[10,10,40]
for x in range(0,21,5):
    w,C=v(D,[x,20-x,40]);print(x,{k:round(float(z),2) for k,z in w.items()},"margin",round(float(2*w[0,1]-sum(w.values())),2))
