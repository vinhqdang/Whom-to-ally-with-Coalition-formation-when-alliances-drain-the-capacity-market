"""Random instances of buffer.py; results appended to a json-lines file, finished seeds are skipped."""
import sys, json, os, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from buffer import job
if __name__=="__main__":
    a,b,out,limit=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],float(sys.argv[4]); t=time.time()
    done={json.loads(l)["seed"] for l in open(out)} if os.path.exists(out) else set()
    ex=ProcessPoolExecutor(max_workers=max(1,os.cpu_count()-1)); F=[ex.submit(job,s) for s in range(a,b) if s not in done]
    with open(out,"a") as f:
        for z in as_completed(F):
            s,p,r=z.result(); f.write(json.dumps(dict(seed=s,p=p,r={k:float(v) for k,v in r.items()} if r else None))+"\n"); f.flush()
            if time.time()-t>limit: [g.cancel() for g in F]; break
    ex.shutdown(cancel_futures=True); print("time",round(time.time()-t))
