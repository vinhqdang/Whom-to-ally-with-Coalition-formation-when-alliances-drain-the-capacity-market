import sys, itertools, numpy as np
sys.dont_write_bytecode=True
from pathlib import Path
REPO=str(Path(__file__).resolve().parents[2])
sys.path[:0]=[REPO+'/experiments',REPO+'/src']
import lazy_range as L
G,c0,T=L.G,L.C0,L.T
from pathlib import Path
_D=L.Data
def load(N,seed): return _D(N,seed)
def core_for(D):
    return L.Core(D)

def parts_of(items):
    if not items: yield (); return
    a=items[0]
    for size in range(0,min(4,len(items))):
        for rest in itertools.combinations(items[1:],size):
            blk=(a,)+rest; rem=[x for x in items if x not in blk]
            for p in parts_of(rem): yield (blk,)+p

class Ref:
    """independent reference from the definitions"""
    def __init__(s,D):
        s.N=D.N; s.ix={S:i for i,S in enumerate(D.B)}
        s.P=list(parts_of(list(range(D.N)))); s.V=D.Vt; s.Q=D.Qt
    def run(s,phi,kappa,detail=False):
        need=[np.inf]+[phi/(G[t]-c0) for t in range(1,T-1)]+[-1.0]
        U=(s.V+kappa*np.array([len(S)*(len(S)-1)/2 for S in s.ix])[:,None]).tolist(); Q=s.Q.tolist(); ix=s.ix
        lc={}
        def level(P):
            for t in range(T):
                if sum(Q[ix[S]][t] for S in P)>=need[t]-1e-7: return t
        stab=[]
        for P in s.P:
            l=level(P); ok=True
            def pays(old,new):
                rest=[S for S in P if S not in old]; l2=level(rest+new)
                return sum(U[ix[S]][l2] for S in new)<(1-2e-4)*sum(U[ix[S]][l] for S in old)
            for i in range(len(P)):
                for j in range(i+1,len(P)):
                    if len(P[i])+len(P[j])<=4 and pays([P[i],P[j]],[tuple(sorted(P[i]+P[j]))]): ok=False;break
                if not ok: break
            if ok:
                for S in P:
                    for m in range(1,len(S)):
                        for A in itertools.combinations(S,m):
                            if S[0] in A and pays([S],[A,tuple(x for x in S if x not in A)]): ok=False;break
                        if not ok: break
                    if not ok: break
            if ok:
                cost=sum(U[ix[S]][l]-(G[l]-c0)*Q[ix[S]][l] for S in P)+phi
                stab.append(cost)
        return (min(stab),max(stab)) if stab else (None,None)

# ---- artificial games -------------------------------------------------
DG=np.concatenate([[0.0],G])
def env(plans):
    a,q=plans[:,0],plans[:,1]
    xs=np.linspace(0,5,101); xs=np.union1d(xs,DG)
    k=np.unique((a[None,:]+xs[:,None]*q[None,:]).argmin(1))
    return plans[k]
def game(N,rng,pool=(0.3,1.0),extra=0.05,gap=0.0,npl=6):
    B=L.blocks(N); plans={}
    for S in B:
        if len(S)==1:
            q=np.sort(rng.uniform(20,1000,npl))[::-1]
            a0=rng.uniform(500,3000); a=[a0]
            sl=np.sort(rng.uniform(0.2,6,npl-1))
            for j in range(1,npl): a.append(a[-1]+sl[j-1]*(q[j-1]-q[j]))
            plans[S]=env(np.c_[a,q])
        else:
            cand=[]
            for m in range(1,len(S)):
                for A in itertools.combinations(S,m):
                    if S[0] not in A: continue
                    Bb=tuple(x for x in S if x not in A)
                    PA,PB=plans[A],plans[Bb]
                    s=(PA[:,None,:]+PB[None,:,:]).reshape(-1,2)
                    cand.append(s)
                    f=rng.uniform(*pool,len(s)); e=rng.exponential(extra,len(s))*s[:,0]
                    e[s[:,0].argmin()]=0 if rng.random()<0.5 else e[s[:,0].argmin()]
                    cand.append(np.c_[s[:,0]+e,s[:,1]*f])
            plans[S]=env(np.vstack(cand))
    D=_D.__new__(_D); D.N=N; D.B=B; D.nb=len(B); D.idx={S:i for i,S in enumerate(B)}
    nb=len(B)
    Vt=np.zeros((nb,T));Qt=np.zeros((nb,T))
    for i,S in enumerate(B):
        P=plans[S]; vals=P[None,:,0]+G[:,None]*P[None,:,1]; k=vals.argmin(1)
        Vt[i]=vals[np.arange(T),k]; Qt[i]=P[k,1]
    Bt=Vt.copy()
    if gap:
        m=np.array([len(S)>1 for S in B])
        u=rng.choice([0.0,0.5,0.999],size=(m.sum(),T),p=[.3,.2,.5])
        Vt[m]=Vt[m]*(1+gap*u)
    D.V0=np.array([sum(plans[(i,)][:,0].min() for i in S) for S in B])
    D.Vt,D.Bt,D.Qt,D.Tm=Vt,Bt,Qt,np.ones((nb,T))
    fill(D)
    return D
def fill(D):
    """tables, built the same way the module does (copied from a real N Data)"""
    B,idx,nb,N=D.B,D.idx,D.nb,D.N
    D.sizes=np.array([len(S) for S in B],np.int32); D.singles=np.arange(N); D.multi=np.flatnonzero(D.sizes>=2)
    D.spl=np.full((nb,7,2),-1,np.int32); D.nspl=np.zeros(nb,np.int32)
    for j,S in enumerate(B):
        for n in range(1,len(S)):
            for A in itertools.combinations(S,n):
                if S[0] in A:
                    D.spl[j,D.nspl[j]]=(idx[A],idx[tuple(x for x in S if x not in A)]); D.nspl[j]+=1
    D.mg=np.full((nb,nb),-1,np.int32)
    for a,A in enumerate(B):
        for b,Bb in enumerate(B):
            u=tuple(sorted(set(A)|set(Bb)))
            if not set(A)&set(Bb) and len(u)<=4: D.mg[a,b]=idx[u]
    D.P=list(L.partitions(list(range(N)))); D.n_parts=len(D.P)
    D.parts=np.full((D.n_parts,N),-1,np.int32); D.plen=np.zeros(D.n_parts,np.int32)
    for p,bl in enumerate(D.P):
        ids=[idx[S] for S in bl]; D.parts[p,:len(ids)]=ids; D.plen[p]=len(ids)
def lazy(core,phi,kappa,sign):
    core.reset(phi,kappa)
    return L.search(core,sign)[0]
