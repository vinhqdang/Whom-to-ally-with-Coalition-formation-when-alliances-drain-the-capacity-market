"""tables and figures of the manuscript from the stored results.  run from the repository root"""
import json, collections, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0,"experiments/stable_structure")
R="results/stable_structure/"; load=lambda p:[json.loads(l) for l in open(R+p)]
plt.rcParams.update({"font.family":"serif","font.size":9,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42})
gap=lambda d:max(0,100*(d["stable"]/d["lp"]-1)); extra=lambda d:max(0,100*(d["stable"]/d["cheapest_found"]-1)); a=lambda f,L:np.array([f(d) for d in L],float)
A=load("inventory_small.jsonl")+load("inventory_large.jsonl"); G=collections.defaultdict(list)
for d in A: G[d["key"][0]].append(d)
rows=[]
for n,L in sorted(G.items()):
    t=a(lambda d:d["time"],L); rows.append(f"{n} & {len(L)} & {int(sum(d['cheapest_found_unstable']>0 for d in L))} & {a(extra,L).max():.2f} & {np.median(a(gap,L)):.2f} & {a(gap,L).max():.2f} & {np.median(a(lambda d:100*(1-d['stable']/d['alone']),L)):.0f} & {np.median(a(lambda d:100*(1-d['stable']/d['together']),L)):.0f} & {np.median(a(lambda d:d['sizes'][0],L)):.0f} & {np.median(t):.1f} & {t.max():.1f} \\\\")
open("paper/tab/size.tex","w").write("\n".join(rows)+"\n")
S=load("inventory_sensitivity.jsonl"); ts,gs,fs=(sorted({d["key"][i] for d in S}) for i in(2,3,4)); rows=[]
for t in ts:
    for g in gs:
        c=[]
        for f in fs:
            L=[d for d in S if d["key"][2:]==[t,g,f]]; assert len(L)==10; c.append(f"{sum(d['cheapest_found_unstable']>0 for d in L)} & {a(extra,L).max():.2f} & {a(gap,L).max():.2f} & {np.median(a(lambda d:d['sizes'][0],L)):.0f}")
        rows.append(f"{t:g} & {g:g} & "+" & ".join(c)+r" \\"+(r"\addlinespace" if g==gs[-1] and t!=ts[-1] else ""))
open("paper/tab/sens.tex","w").write("\n".join(rows)+"\n")
for name,L in(("size grid",A),("sensitivity",S),("both",A+S)): print(name,len(L),"unstable",sum(d["cheapest_found_unstable"]>0 for d in L),"undecided",sum(d["undecided"]>0 for d in L),"max extra %.3f"%a(extra,L).max(),"max gap %.3f"%a(gap,L).max(),"gap<.001:",int((a(gap,L)<1e-3).sum()),"gap<1:",int((a(gap,L)<1).sum()),"lp not exact",sum(not d["lp_exact"] for d in L),"median time %.1f max %.1f"%(np.median(a(lambda d:d["time"],L)),a(lambda d:d["time"],L).max()))
print("lemma certifies",sum(d["certified"] for d in S),"of",sum(d["pairs_or_more"] for d in S),"groups; all together cheapest stable in",sum(len(d["sizes"])==1 for d in S))
for k,v in(("t",2),("g",3),("f",4)): print(k,{x:(sum(d["cheapest_found_unstable"]>0 for d in S if d["key"][v]==x),round(max(extra(d) for d in S if d["key"][v]==x),3)) for x in sorted({d["key"][v] for d in S})})
# figure 1: equal firms, one site, no safety stock
def pos(n,q):
    g=2*q/(n*(n-1)); c=[0]+[1+g*k*(k-1)/2 for k in range(1,n+1)]; ok=[k for k in range(1,n+1) if k==1 or g*k*(k-1)/2<=1+1e-12]
    def dp(s):
        f=[0]
        for m in range(1,n+1): f.append(min(c[k]+f[m-k] for k in s if k<=m))
        return f[n]
    return dp(ok)/dp(range(1,n+1))
q=np.r_[np.linspace(.5,.9999,60),np.linspace(1.0001,6,900)]; fig,ax=plt.subplots(figsize=(4.6,2.7)); top=0
for n,ls,col in((4,":","#D55E00"),(10,"--","#0072B2"),(40,"-","black")):
    y=[pos(n,x) for x in q]; top=max(top,max(y)); ax.plot(q,y,ls,color=col,lw=1.3,label=f"{n} firms")
ax.axhline(1.25,color="gray",lw=.7); ax.text(6,1.252,"5/4",ha="right",va="bottom",color="gray"); ax.set(xlabel="coordination cost of all firms together / site cost",ylabel="price of stability",ylim=(.99,1.28)); ax.legend(frameon=False,loc="upper right",bbox_to_anchor=(1,.93)); fig.tight_layout(); fig.savefig("paper/fig/onesite.pdf",metadata={"CreationDate":None}); print("figure 1 peak %.4f"%top,"peaks",{n:round(max(pos(n,x) for x in q),4) for n in(4,10,40)})
