import json,sys,itertools,time,numpy as np,networkx as nx
N=20;E=list(itertools.combinations(range(N),2))
def mwm(w,drop=()):
    G=nx.Graph();G.add_weighted_edges_from((i,j,w[k]) for k,(i,j) in enumerate(E) if w[k]>0 and i not in drop and j not in drop)
    m=nx.max_weight_matching(G);s=[k for k,(i,j) in enumerate(E) if (i,j) in m or (j,i) in m];return sum(w[k] for k in s),s
class Inst:
    def __init__(s,f):
        d=json.load(open(f));s.tr=[o["tr"] for o in d];s.T=np.array([t[-1][0] for t in s.tr])
        s.true=np.array([t[-1][1] for t in s.tr]);s.lp=np.array([next(x[2] for x in t if x[2]<1e8) for t in s.tr])
    def at(s,k,t):
        lo=0.;hi=1e9
        for a,l,h in s.tr[k]:
            if a>t+1e-9:break
            lo=max(lo,l);hi=min(hi,h)
        return lo,hi
def run(I,mode,eps=.01,q=0.,hi0=None,slice_=.5,pre=0.):
    """mode full: an edge that is needed is solved to its own tolerance; mode part: in slices, only while it matters"""
    t=np.zeros(len(E));lo=np.zeros(len(E));hi=I.lp.copy() if hi0 is None else np.minimum(I.lp,hi0);cost=pre
    def adv(k,dt):
        nonlocal cost
        nt=min(I.T[k],t[k]+dt);cost+=nt-t[k];t[k]=nt;l,h=I.at(k,nt);lo[k]=max(lo[k],l);hi[k]=min(hi[k],h)
    if q>0:
        for k in range(len(E)): adv(k,q)
    while True:
        U,M=mwm(hi);L,_=mwm(lo)
        if U-L<=eps*max(L,1e-9) or all(t[k]>=I.T[k]-1e-9 for k in M): break
        if mode=="full":
            for k in M:
                while t[k]<I.T[k]-1e-9 and hi[k]-lo[k]>eps*max(lo[k],.1*L/(N/2)): adv(k,.25)
            if all(hi[k]-lo[k]<=eps*max(lo[k],.1*L/(N/2)) or t[k]>=I.T[k]-1e-9 for k in M):
                U,M2=mwm(hi)
                if M2==M: break
        else:
            C=[k for k in M if t[k]<I.T[k]-1e-9];k=max(C,key=lambda k:hi[k]-lo[k]);adv(k,slice_)
    return cost,L,U,int((t>0).sum()),t
if __name__=="__main__":
    for f in sys.argv[1:]:
        I=Inst(f);W,_=mwm(I.true);print(f,"all",round(I.T.sum()),"opt",round(W),"LP matching",round(mwm(I.lp)[0]))
        for mode,q in [("full",0),("full",1),("full",2),("full",4),("full",6),("part",0),("part",2)]:
            c,L,U,n,_=run(I,mode,q=q);print("  %s q%g cost %.0f (%.0f%%) lo %.0f hi %.0f touched %d"%(mode,q,c,100*c/I.T.sum(),L,U,n))
