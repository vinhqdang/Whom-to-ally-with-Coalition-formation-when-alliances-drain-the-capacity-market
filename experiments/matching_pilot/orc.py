from oracle import *
k,s,w=sys.argv[1:4];I=Inst(f"rec_{k}_{s}.json");p=pickle.load(open(f"pb_{k}_{s}.pkl","rb"))
b=min(run(I,"full",q=q)[0] for q in(1,2,4,6));print(k,s,w,"baseline %.0f"%b,"oracle (value, bound)",oracle(I,None if w=="lp" else p[2]),flush=True)
