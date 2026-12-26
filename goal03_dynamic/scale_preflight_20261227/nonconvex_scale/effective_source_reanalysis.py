"""No new acquisitions: reanalyze previously archived actual finite-burn R4 moments.
Exact decomposition; conditional development summaries, not invariant confidence."""
import numpy as np,json
from pathlib import Path
u=4/3;g=.02*np.sqrt(3/4)
def run(f,rs):
    M=np.load(f)['mom'];out=[]
    for i,r in enumerate(rs):
        z,V,G,x3=np.moveaxis(M[:,i],-1,0)
        q2=V-z*z;q3=x3-z**3-3*z*q2
        a=g*G;c=-u*q3/6;s=a+c;restore=-r*z-u*z**3/6-u*z*q2/2;total=s+restore
        vals=np.stack([z,q2,q3,a,c,s,restore,total],axis=-1)
        rows=[]
        for l,h in zip([-10,-1,-.5,0,.5,1,1.5,2,2.5,3,3.5,4],[-1,-.5,0,.5,1,1.5,2,2.5,3,3.5,4,10]):
            keep=(z>=l)&(z<h)
            if int(keep.sum())<10:continue
            # chain support and max interval not confidence
            rows.append(dict(bins=[l,h],n=int(keep.sum()),chains=int(np.count_nonzero(keep.sum(0))),mean=vals[keep].mean(0).tolist()))
        out.append(dict(rprime=r,mean=vals.mean(axis=(0,1)).tolist(),chain_means=vals.mean(axis=0).tolist(),bin=rows))
    return out
out=dict(scope='archived development finite-step finite-burn explicit exponential Euler, no invariant or continuum certification; zero-mode source decomposition',columns=['z','q2','q3','gG','minus_uq3/6','effective_source','restoring','total_drift'],fine=run('active_wide_202612270564.npz',[-1.75,-1.25]),wide=run('active_wide_202612270563.npz',[-6.,-4.,-2.5,-1.5,-.5,1.5]))
Path('effective_source_reanalysis.json').write_text(json.dumps(out,indent=2)+'\n')
for label in ['fine','wide']:
 for row in out[label]:
    print(label,row['rprime'],np.round(row['mean'],4))
    print(' bins',[(b['bins'],b['n'],b['chains'],round(b['mean'][5],3))for b in row['bin']if b['bins'][0]<1.5])
