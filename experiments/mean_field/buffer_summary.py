"""Summary of buffer.jsonl and buffer_stay.jsonl."""
import json, sys
import numpy as np
D="results/mean_field/"; L=lambda f:{d["seed"]:d for d in map(json.loads,open(D+f))}
A,S=L("buffer.jsonl"),L("buffer_stay.jsonl"); ok=[d for d in A.values() if d["r"] and d["r"]["n"]>0]
R=[d for d in ok if d["r"]["Ws"]-d["r"]["alone"]>.01*-d["r"]["Ws"]]; q=lambda v:"median %.2f, 90th percentile %.2f, max %.2f"%(np.median(v),np.quantile(v,.9),max(v))
print("instances",len(A),"solved with an equilibrium inside the range",len(ok),"and pairing worth at least 1% of cost",len(R),"| several equilibria in",sum(d["r"]["n"]>1 for d in R))
def show(R,name):
    r=[d["r"] for d in R]; dq=np.array([(x["qe"]-x["qs"])/3 for x in r])                                    # in units of one demand step
    print(f"\n{name} ({len(R)})\nequilibrium stock above the best by >0.02 steps: {(dq>.02).mean():.2f}, below: {(dq<-.02).mean():.2f}, median difference {np.median(dq):.3f} steps")
    print("cost above the best stock, same switching rules, %:",q([100*(x["Ws"]-x["We"])/-x["Ws"] for x in r])); print("same, as % of what pairing saves:",q([100*(x["Ws"]-x["We"])/(x["Ws"]-x["alone"]) for x in r]))
    return r
r=show(R,"ALL"); c=lambda a,b:q([100*(x[a]-x[b])/-x["We"] for x in r])
print("\ncost saved from the equilibrium, % of cost\n  best stock, free leaving:",c("Ws","We"),"\n  equilibrium stock, best leaving threshold:",c("Wt","We"),"\n  both:",c("Wb","We"))
print("share where the threshold alone saves more than stock alone: %.2f"%np.mean([x["Wt"]>x["Ws"] for x in r]))
print("more stock lowers the rate of being left in %.2f of instances"%np.mean([x["leave_up"]<x["leave"] for x in r]))
B=[d for d in R if d["seed"] in S and S[d["seed"]]["r"] and S[d["seed"]]["r"]["n"]>0]
a=np.array([(d["r"]["qe"]-d["r"]["qs"])/3 for d in B]); s=np.array([(S[d["seed"]]["r"]["qe"]-S[d["seed"]]["r"]["qs"])/3 for d in B])
print(f"\nNOBODY MAY LEAVE, same instances ({len(B)}): median stock error {np.median(s):.3f} steps against {np.median(a):.3f} with leaving; over-stocking {(s>.02).mean():.2f} against {(a>.02).mean():.2f}; leaving raises the error in {(a>s).mean():.2f}")
l=lambda x:100*(x["Ws"]-x["We"])/-x["Ws"]; print("cost loss % with leaving:",q([l(d["r"]) for d in B]),"| without:",q([l(S[d["seed"]]["r"]) for d in B]))
for h in(.05,.15,.4):
    X=[d for d in R if d["p"]["h"]==h]; 
    if X: show(X,f"h={h}")
z=[(d["r"],S[d["seed"]]["r"]) for d in B]
print("\nFREE LEAVING AGAINST NO LEAVING, each at its own equilibrium stock: free leaving cheaper in %.2f; stock higher without leaving in %.2f; cost change from a ban, %%: median %.2f, 10th %.2f, 90th %.2f"%(np.mean([a["We"]>b["We"] for a,b in z]),np.mean([b["qe"]>a["qe"] for a,b in z]),*np.quantile([100*(a["We"]-b["We"])/-a["We"] for a,b in z],[.5,.1,.9])))
