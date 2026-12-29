from pilot import *
import json
def rec(a):
    k,seed,i,j=a
    cfg=StayConfig(name="p",N=20,kappa=k); inst=generate_stay(cfg,seed); prep=Prepared(inst)
    prep._ir[("ir",i,j)]={"S_inc":0}; tr=[]
    sv=prep.alone(i)[0]+prep.alone(j)[0]
    o=highspy.Highs.run
    def run(self):
        if any(t==highspy.HighsVarType.kInteger for t in self.getLp().integrality_):
            t0=time.thread_time()
            def cb(e):
                h=sv-e.data_out.mip_dual_bound; l=max(0.,sv-e.data_out.mip_primal_bound)
                if not tr or h<tr[-1][2]-.5 or l>tr[-1][1]+.5: tr.append((round(time.thread_time()-t0,3),round(l,2),round(min(h,1e9),2)))
            self.cbMipInterrupt+=cb
            r=o(self); tr.append((round(time.thread_time()-t0,3),None,None)); return r
        return o(self)
    highspy.Highs.run=run
    try: r=solve_pair(inst,i,j,"stay",gamma=G,delta=D,abs_gap=1.,time_limit=400,prep=prep)
    finally: highspy.Highs.run=o
    tr[-1]=(tr[-1][0],round(r["S_inc"],2),round(r["S_ub"],2))
    return dict(i=i,j=j,sumV=sv,status=r["status"],tr=tr)
if __name__=="__main__":
    k=float(sys.argv[1])
    for s in map(int,sys.argv[2].split(",")):
        with ProcessPoolExecutor(4) as p: out=list(p.map(rec,[(k,s,i,j) for i,j in itertools.combinations(range(20),2)]))
        json.dump(out,open(f"rec_{int(k)}_{s}.json","w")); print(k,s,sum(o["tr"][-1][0] for o in out),flush=True)
