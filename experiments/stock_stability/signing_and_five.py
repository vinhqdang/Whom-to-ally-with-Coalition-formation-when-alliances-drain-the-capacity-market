# check 1: before the stock move every pair can sign the same deal -> margin at signing time does not depend on the planned move
import numpy as np, itertools
from three_plants import v
from scipy.optimize import linprog
D=np.array([[9,11,11],[11,9,11],[11,11,9]])
I=[10,10,10]
w,C=v(D,I);print("signing stage: best pairing",max(w.values()),"fractional",sum(w.values())/2)
# check 2: five plants, stock moved only inside matched pairs; LP: exists u?
r=np.random.default_rng(9);P=list(itertools.combinations(range(5),2))
def gv(D,I):
    c=lambda T:np.maximum(D[:,T].sum(1)-sum(I[t] for t in T),0).mean()
    s=[c([i]) for i in range(5)];return {p:s[p[0]]+s[p[1]]-c(list(p)) for p in P}
Ms=[(p,q) for p,q in itertools.combinations(P,2) if not set(p)&set(q)]
def stable(w,M):
    val=sum(w[p] for p in M)
    A=np.zeros((10,5));
    for k,p in enumerate(P):A[k,list(p)]=-1
    return linprog(np.ones(5),A_ub=A,b_ub=[-w[p] for p in P],bounds=(0,None)).fun<=val+1e-9
un=fx=0
for _ in range(1200):
    D=r.integers(0,21,(5,5));I=[int(x) for x in r.integers(5,16,5)]
    w=gv(D,I);M=max(Ms,key=lambda m:w[m[0]]+w[m[1]])
    if stable(w,M):continue
    un+=1;(a,b),(c,d)=M;S,T=I[a]+I[b],I[c]+I[d];ok=False
    for x in range(0,S+1,2):
        for y in range(0,T+1,2):
            J=I[:];J[a],J[b],J[c],J[d]=x,S-x,y,T-y
            if stable(gv(D,J),M): ok=True;break
        if ok:break
    fx+=ok
print("5 plants: unstable",un/1200,"fixable on even grid",fx/un,un)
