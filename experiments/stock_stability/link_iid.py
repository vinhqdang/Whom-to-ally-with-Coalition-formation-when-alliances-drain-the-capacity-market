"""Three identical plants, independent normal demand (mean 10, sd s), equal stock 10: unstable range of link costs [L,U] (one large sample per row)."""
import numpy as np
from link_interval import gross
for s in (1.,3.):
    for corr in (0.,.5):
        out=[]
        for seed in range(5):
            r=np.random.default_rng(seed); z=r.normal(size=(100000,3)); c=r.normal(size=(100000,1)); D=10+s*(np.sqrt(1-corr)*z+np.sqrt(corr)*c); J=np.full(3,10.)
            v=np.mean([gross(D,J,[e]) for e in((0,1),(0,2),(1,2))]); g2=gross(D,J,[(0,1),(0,2)]); g3=gross(D,J,[(0,1),(0,2),(1,2)])
            out.append((v,g2,g3,max(2*g2-3*v,(2*g3-3*v)/3)))
        v,g2,g3,l=np.mean(out,0); print(f"sd {s} corr {corr}: pair {v:.4f} two links {g2:.4f} three links {g3:.4f} | unstable for f in ({l:.4f},{v:.4f}) = {1-l/v:.2f} of the range where cooperation pays; sd of L over seeds {np.std([o[3] for o in out]):.4f}")
