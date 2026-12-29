from oracle import *
k,s=sys.argv[1],sys.argv[2];I=Inst(f"rec_{k}_{s}.json");p=pickle.load(open(f"pb_{k}_{s}.pkl","rb"));W=mwm(I.true)[0]
print("matching bound / opt: const %.2f opt40 %.2f opt15 %.2f"%tuple(mwm(p[a])[0]/W for a in(0,2,4)))
for n,h,c in (("lp",None,0),("const",p[0],p[1]),("opt40",p[2],p[3]),("opt15",p[4],p[5]),("opt40 free",p[2],0)):
    print(n,"pre %.0f"%c,[(m,q,round(run(I,m,q=q,hi0=h,pre=c)[0])) for m,q in(("full",0),("full",1),("part",0))],flush=True)
print("oracle after opt40 bounds, price time free:",oracle(I,p[2]))
