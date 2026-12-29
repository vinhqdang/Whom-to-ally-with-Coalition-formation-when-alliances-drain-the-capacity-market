"""cheapest certificate knowing every trajectory: LP over duals (u, blossom ignored => odd-set via triangle/all small sets skipped) - reported as estimate"""
from sim import *
import pickle
from scipy.optimize import milp,LinearConstraint,Bounds
import scipy.sparse as sp
def oracle(I,hi0=None,eps=.01,grid=(0,.05,.1,.25,.5,1,2,3,4,5,6,8,10,13,17,22,30,45,70,1e4)):
    """choose stop time per pair and node duals u: hi_e(t_e)<=u_i+u_j, sum u <= (1+eps)*W ; minimise time.  Fractional matching dual -> valid certificate; odd sets could make it cheaper"""
    W=mwm(I.true)[0];hi0=I.lp if hi0 is None else hi0;nv=N;c=[0]*N;r=[];cc=[];v=[];lo=[];ub=[];row=0;eq=[]
    for k,(i,j) in enumerate(E):
        z=[]
        for t in grid:
            c.append(min(t,I.T[k]));h=min(I.at(k,t)[1],hi0[k]) if t>0 else min(I.lp[k],hi0[k]);z.append((nv,h));nv+=1
            if t>=I.T[k]:break
        for a,h in z: r.append(row);cc.append(a);v.append(1)
        lo.append(1);ub.append(1);row+=1
        for a,h in z: r.append(row);cc.append(a);v.append(h)
        r+=[row,row];cc+=[i,j];v+=[-1,-1];lo.append(-np.inf);ub.append(0);row+=1
    r+=[row]*N;cc+=range(N);v+=[1]*N;lo.append(-np.inf);ub.append((1+eps)*W);row+=1
    tri={}
    for S in itertools.combinations(range(N),3):
        c.append(0);tri[S]=nv;nv+=1
        r.append(row-1);cc.append(tri[S]);v.append(1)
        for a,b in itertools.combinations(S,2): r.append(2*E.index((a,b))+1);cc.append(tri[S]);v.append(-1)
    itg=[0]*N+[1]*(nv-N-len(tri))+[0]*len(tri);up=np.r_[np.full(N,np.inf),np.ones(nv-N-len(tri)),np.full(len(tri),np.inf)]
    x=milp(np.array(c),constraints=LinearConstraint(sp.csc_matrix((v,(r,cc)),shape=(row,nv)),lo,ub),integrality=np.array(itg),bounds=Bounds(0,up),options=dict(time_limit=150,mip_rel_gap=.03))
    return x.fun if x.x is not None else None,x.get("mip_dual_bound")
if __name__=="__main__":
    I=Inst("rec_4_0.json");print("oracle LP start",oracle(I))
    p=pickle.load(open("pb_4_0.pkl","rb"));print("price const + ",p[1],oracle(I,p[0]),"opt +",p[3],oracle(I,p[2]))
