"""Artificial games with solver errors inside the gap and volumes next to the thresholds. Usage: WORKER SINGLE(0|1); runs 55 s."""
from h import *
import sys,time,collections
w=int(sys.argv[1]); single=int(sys.argv[2]); t0=time.time(); st=collections.Counter(); g=0
while time.time()-t0<55:
    seed=5000+100000*w+g; g+=1; rng=np.random.default_rng(seed); N=int(rng.integers(2,5))
    D=game(N,rng,pool=(0.9,1.0),extra=0.0,gap=1e-4,npl=1 if single else 2)
    C=core_for(D); R=Ref(D)
    # containment of solver-output Q with every item of the top ticks solved
    C.reset(1,0); m=(rng.random((D.nb,T))<0.4); m[:,-1]=1; m[D.singles]=1; C.solved[:]=m; C.lib.lz_refresh(C.ctx)
    d=np.maximum(C.qlo-D.Qt, D.Qt-C.qhi)/D.Qt
    st['slope_viol']+=int(((d>1e-9)&(C.solved==0)).sum()); st['worst']=max(st['worst'],float(d[C.solved==0].max()) if (C.solved==0).any() else 0)
    st['val_viol']+=int((((C.lo-D.Vt)/D.Vt>1e-9)|((D.Vt-C.hi)/D.Vt>1e-9))[C.solved==0].sum())
    for cell in range(12):
        P=R.P[rng.integers(len(R.P))]; t=int(rng.integers(1,T-1))
        phi=float(sum(D.Qt[D.idx[S],t] for S in P)*(G[t]-c0)*(1+rng.uniform(-3e-5,8e-5))); kap=float(rng.choice([0,rng.uniform(0,300)]))
        a=R.run(phi,kap)
        for sg,i in ((1,0),(-1,1)):
            v=lazy(C,phi,kap,sg); st['runs']+=1
            if not L.same(v,a[i]):
                st['mismatch']+=1
                if st['mismatch']<3: print('MISMATCH seed',seed,'N',N,'phi',repr(phi),'kap',repr(kap),'sign',sg,'lazy',v,'ref',a[i])
print(w,single,g,dict(st))
