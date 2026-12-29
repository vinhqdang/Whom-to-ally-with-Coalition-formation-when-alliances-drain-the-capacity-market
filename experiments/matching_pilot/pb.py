from dual import *
import pickle
from ally.stay import _ev
E=list(itertools.combinations(range(20),2))
def prep_(k,s):
    inst=generate_stay(StayConfig(name="p",N=20,kappa=k),s);pr=Prepared(inst);return inst,[float(_ev(pr.V(i)[0],0.)) for i in range(20)]
def job(a):
    k,s,kind,x=a;inst,V0=prep_(k,s);t=time.thread_time()
    if kind=="c": r=[psig(inst,V0[i],i,np.full(NN,x))[0] for i in range(20)]
    else:
        L=[];opt(inst,V0,E[x],40,log=L);r=L
    return a,r,time.thread_time()-t
if __name__=="__main__":
    k,s=float(sys.argv[1]),int(sys.argv[2])
    with ProcessPoolExecutor(4) as p: R=list(p.map(job,[(k,s,"c",l) for l in np.linspace(3,18,8)]+[(k,s,"o",q) for q in range(190)],chunksize=4))
    h=np.full(190,np.inf);tc=0;ho=h.copy();h15=h.copy();to=0
    for a,r,t in R:
        if a[2]=="c": h=np.minimum(h,[r[i]+r[j] for i,j in E]);tc+=t
        else: ho[a[3]]=r[-1];h15[a[3]]=r[min(15,len(r)-1)];to+=t
    pickle.dump((h,tc,np.minimum(h,ho),tc+to,np.minimum(h,h15),tc+to*.4),open(f"pb_{int(k)}_{s}.pkl","wb"));print(tc,to)
