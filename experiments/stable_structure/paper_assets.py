"""tables and figures of the manuscript from the stored results.  run from the repository root"""
import json, collections, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0,"experiments/stable_structure")
R="results/stable_structure/"; load=lambda p:[json.loads(l) for l in open(R+p)]
plt.rcParams.update({"font.family":"serif","font.serif":["STIXGeneral"],"mathtext.fontset":"stix","font.size":8,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42})
gap=lambda d:max(0,100*(d["stable"]/d["lp"]-1)); extra=lambda d:100*(d["stable"]/d["cheapest_found"]-1); a=lambda f,L:np.array([f(d) for d in L],float); T={}
X,S=load("exact.jsonl"),load("inventory_sensitivity.jsonl"); A=load("inventory_small.jsonl")+load("inventory_large.jsonl"); G=collections.defaultdict(list)
assert len(X)==len(S)==360 and len(A)==414
for d in A+S: G[d["key"][0] if len(d["key"])==4 else "B"].append(d); assert d["stable"]>=d["cheapest_found"]*(1-1e-9)>=d["lp"]*(1-2e-6) and d["undecided"]==0
for d in X: assert d["cg_lp"]*(1-1e-6)<=d["cheapest"]<=d["stable"] and d["cg_cheapest"]>=d["cheapest"]*(1-1e-7) and d["cg_stable"]>=d["stable"]*(1-1e-7)
un=lambda L:sum(d["cheapest_found_unstable"]>0 for d in L); rows=[]; B=G.pop("B")
for n,L in sorted(G.items()):
    t=a(lambda d:d["time"],L); rows.append(f"{n} & {len(L)} & {un(L)} & {a(extra,L).max():.2f} & {np.median(a(gap,L)):.2f} & {a(gap,L).max():.2f} & {np.median(a(lambda d:100*(1-d['stable']/d['alone']),L)):.0f} & {np.median(a(lambda d:100*(1-d['stable']/d['together']),L)):.0f} & {np.median(a(lambda d:d['sizes'][0],L)):.0f} & {np.median(t):.1f} & {t.max():.1f} \\\\")
T.update(Cmed=f"{np.median(t):.0f}",Cmax=f"{t.max():.0f}",Cgap=f"{a(gap,A).max():.2f}"); lpcut=sum(not d["lp_exact"] for d in A); cut=sum(d["search_cut"] for d in A)
T["Ccut"]=(f" In {lpcut} game{'s' if lpcut>1 else ''} the linear program reached its time limit; the bound is valid." if lpcut else "")+(f" In {cut} game{'s' if cut>1 else ''} an integer program or the search as a whole reached its time limit." if cut else "")
open("paper/tab/size.tex","w").write("\n".join(rows)+"\n")
ts,gs,fs=(sorted({d["key"][i] for d in S}) for i in(2,3,4))
def table(name,L,cell):
    rows=[]
    for t in ts:
        for g in gs:
            c=[]
            for f in fs: Q=[d for d in L if d["key"][2:]==[t,g,f]]; assert len(Q)==10; c.append(cell(Q))
            rows.append(f"{t:g} & {g:g} & "+" & ".join(c)+r" \\"+(r"\addlinespace" if g==gs[-1] and t!=ts[-1] else ""))
    open(f"paper/tab/{name}.tex","w").write("\n".join(rows)+"\n")
pos_=lambda d:d["stable"]/d["cheapest"]; hit=lambda k,d:d["cg_"+k]<=d[k]*(1+1e-6)
table("sens",S,lambda Q:f"{un(Q)} & {a(extra,Q).max():.2f} & {a(gap,Q).max():.2f}"); table("exact",X,lambda Q:f"{sum(d['unstable_groups']>0 for d in Q)} & {a(pos_,Q).max():.3f}")
P=[d for d in X if d["unstable_groups"]]; assert all(pos_(d)>1+1e-7 for d in P) and all(pos_(d)<1+1e-7 for d in X if not d["unstable_groups"])
T.update(Xpos=len(P),Xmax=f"{max(map(pos_,P)):.3f}",Xmed=f"{np.median([pos_(d) for d in P]):.3f}",Xg8=sum(d["key"][3]==8 for d in P),Xall=sum(d["sizes_cheapest"]==[14] for d in P),Xfree=sum(hit("cheapest",d) for d in X),Xstab=sum(hit("stable",d) for d in X),Xbind=sum(hit("stable",d) for d in P),Xerr=f"{max(100*(d['cg_stable']/d['stable']-1) for d in X):.2f}",Xlpgap=f"{max(100*(d['stable']/d['cg_lp']-1) for d in X):.1f}")
C=[d for d in S if d["key"][3:]==[8,400]]; cb=sum(d["search_cut"] for d in S); T["Bcut"]=f" In {cb} game{'s' if cb>1 else ''} an integer program reached its time limit." if cb else ""; T.update(Bpos=un(S),Bprem=f"{a(extra,S).max():.2f}",Bgap=f"{a(gap,S).max():.2f}",Bsmall=int((a(gap,S)<1).sum()),Bcert=sum(d["certified"] for d in S),Bgroups=sum(d["pairs_or_more"] for d in S)); assert un([d for d in C if d["key"][2]<200])==0
Ds,Ms=load("exact_sites.jsonl"),load("margins.jsonl"); assert len(Ds)==240 and all(d["cg_lp"]*(1-1e-6)<=d["cheapest"]<=d["stable"] for d in Ds); m=np.array([x for d in Ms for x in d["margins"]]); sci=lambda x:"%.1f\\cdot10^{%d}"%(np.floor(10*x/10.**np.floor(np.log10(x)))/10,np.floor(np.log10(x)))
T.update(Dpos=sum(pos_(d)>1+1e-7 for d in Ds),Dmax=f"{max(map(pos_,Ds)):.3f}",Dfree=sum(hit("cheapest",d) for d in Ds),Dstab=sum(hit("stable",d) for d in Ds),Xshare=sum(d["key"][4]>0 for d in P),Mbad=int((m<0).sum()),Mgood=int((m>=0).sum()),Mneg=sci(-m[m<0].max()),Mpos=sci(m[m>=0].min()),Xmin=sci(min(pos_(d)-1 for d in P+Ds if pos_(d)>1+1e-7)),Xglob=sum(d["cheapest"]>d["cg_lp"]*(1+1e-5) for d in X),Dglob=sum(d["cheapest"]>d["cg_lp"]*(1+1e-5) for d in Ds))
E_=X+Ds; no=[d for d in E_ if d["cheapest"]>d["cg_lp"]*(1+1e-5)]; fr=sum(pos_(d)<=1+1e-7 for d in no); assert len(no)-fr==sum(pos_(d)>1+1e-7 for d in E_) and all(d["lp_exact"] for d in A+S); T.update(Gno=len(no),Gfree=fr,Gpct=f"{100*fr/len(no):.0f}")
json.dump(T,open("paper/tab/numbers.json","w"),indent=0); print(T); print("largest exact values",sorted(((round(pos_(d),4),d["key"]) for d in P),reverse=True)[:5])
print("time of the exact method: median %.2f max %.1f"%(np.median([d["time"] for d in X]),max(d["time"] for d in X))); print("set C unstable",un(A),"set B largest group",np.median(a(lambda d:d["sizes"][0],S)))
# figure 1: equal firms, one site, no safety stock
def pos(n,q):
    g=2*q/(n*(n-1)); c=[0]+[1+g*k*(k-1)/2 for k in range(1,n+1)]; ok=[k for k in range(1,n+1) if k==1 or g*k*(k-1)/2<=1+1e-12]
    def dp(s):
        f=[0]
        for m in range(1,n+1): f.append(min(c[k]+f[m-k] for k in s if k<=m))
        return f[n]
    return dp(ok)/dp(range(1,n+1))
q=np.r_[np.linspace(.5,.9999,60),np.linspace(1.0001,6,900)]; fig,ax=plt.subplots(figsize=(4.6,2.7)); top=0
for n,ls,col in((4,":","#f47230"),(10,"--","#257de0"),(40,"-","black")):
    y=[pos(n,x) for x in q]; top=max(top,max(y)); ax.plot(q,y,ls,color=col,lw=1.3,label=f"{n} firms")
ax.axhline(1.25,color="gray",lw=.7); ax.text(6,1.252,"5/4",ha="right",va="bottom",color="gray"); ax.set(xlabel="coordination cost of all firms together / site cost",ylabel="price of stability",ylim=(.99,1.28)); ax.legend(frameon=False,loc="upper right",bbox_to_anchor=(1,.93)); fig.tight_layout(); fig.savefig("paper/fig/onesite.pdf",metadata={"CreationDate":None}); print("figure 1 peak %.4f"%top,"peaks",{n:round(max(pos(n,x) for x in q),4) for n in(4,10,40)})
