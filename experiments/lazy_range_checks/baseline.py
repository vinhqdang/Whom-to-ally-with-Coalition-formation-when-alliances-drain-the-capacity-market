"""Exact evaluation without ranges, as a baseline. Usage: SEED VARIANT; A2 = fixed order from the free bounds, B = order updated with the bounds."""
from h import *
import sys,json,heapq,time
s=int(sys.argv[1]); variant=sys.argv[2]; N=10
D=load(N,s); C=core_for(D); summ=json.load(open(REPO+f'/results/lazy_range/summary_N10_s{s}.json'))
ix=D.idx; V=D.Vt.tolist(); Q=D.Qt.tolist(); size=D.sizes.tolist(); B=D.B
P=[[ix[S] for S in p] for p in D.P]
spl=[[(int(D.spl[j,m,0]),int(D.spl[j,m,1])) for m in range(D.nspl[j])] for j in range(D.nb)]; mg=D.mg.tolist()
total=len(D.multi)*T; t_start=time.time()
def run(cell,sign,asked,dynamic,from_lmin):
    phi,kap=cell['phi'],cell['kappa']; kp=[kap*n*(n-1)/2 for n in size]
    h=[1e300]+[phi/(G[t]-c0) for t in range(1,T-1)]+[-1.0]
    C.reset(phi,kap); start=[1]*D.nb
    if from_lmin: qhi=C.qhi.copy().tolist()
    keys=[]
    for p in range(len(P)):
        C.eval(p); keys.append(((C.out[0] if sign>0 else -C.out[1]),p))
    keys.sort(); 
    def q(S,t):
        if size[S]>1 and (S,t) not in asked:
            asked.add((S,t))
        if dynamic and size[S]>1 and not C.solved[S,t]: C.solve(S,t)
        return Q[S][t]
    def u(S,t):
        q(S,t); return V[S][t]+kp[S]
    if from_lmin:
        def level(bl):
            t=1
            while sum(qhi[S][t] for S in bl) < h[t]-1e-7: t+=1
            while True:
                if sum(q(S,t) for S in bl)>=h[t]-1e-7: return t
                t+=1
    else:
        def level(bl):
            t=1
            while True:
                if sum(q(S,t) for S in bl)>=h[t]-1e-7: return t
                t+=1
    def stable(b,l):
        m=len(b)
        def pays(old,new):
            nb_=[x for x in b if x not in old]+list(new); l2=level(nb_)
            return sum(u(S,l2) for S in new)<(1-2e-4)*sum(u(S,l) for S in old)
        for i in range(m):
            for j in range(i+1,m):
                g=mg[b[i]][b[j]]
                if g>=0 and pays((b[i],b[j]),(g,)): return False
        for S in b:
            for A,Bb in spl[S]:
                if pays((S,),(A,Bb)): return False
        return True
    inc=None; heap=keys; n=0   # sorted list is a valid heap
    while heap:
        k,p=heapq.heappop(heap)
        if inc is not None and k>=sign*inc: break
        if dynamic:
            C.eval(p); new=float(C.out[0] if sign>0 else -C.out[1])
            if new>k+1e-12*(1+abs(k)): heapq.heappush(heap,(new,p)); continue
        n+=1
        b=P[p]; l=level(b)
        cost=sum(u(S,l)-(G[l]-c0)*q(S,l) for S in b)+phi
        if inc is not None and sign*cost>=sign*inc: continue
        if stable(b,l): inc=float(cost)
    return inc,n
out=[]
for cell in summ['cells']:
    res={}
    for name,sign,ref in (('best',1,cell['ref_best']),('worst',-1,cell['ref_worst'])):
        asked=set(); v,n=run(cell,sign,asked,variant=='B',variant!='A1')
        assert L.same(v,ref),(v,ref); res[name]=(100*len(asked)/total,n,asked)
    res['both']=100*len(res['best'][2]|res['worst'][2])/total
    print(cell['r'],cell['k'],'%.2f %.2f %.2f'%(res['best'][0],res['worst'][0],res['both']),'scanned',res['best'][1],res['worst'][1],'%.0fs'%(time.time()-t_start),flush=True)
