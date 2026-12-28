"""Existing approved unordered snapshots only; no temporal info or new trajectories.
Full nonzero shell orbit energy-spin covariance, Gaussian Poisson control.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H
from pathlib import Path
import numpy as np,json,hashlib
P=Path(__file__).parent;m=6547816333015511/2251799813685248
def setup(M):
 out=[]
 for K in (9,18,45):
  pairs=[]
  for i in np.flatnonzero(M.K==K):
   k=M.keys[i];ps=[];qs=[]
   for p,pp in enumerate(M.keys):
    q=M.idx.get(tuple(-k-pp),-1)
    if q>=0:ps.append(p);qs.append(q)
   p=np.array(ps);q=np.array(qs);rate=1/(M.K[i]+M.K[p]+M.K[q]+3*m)
   ok=(p!=M.i0)&(q!=M.i0)
   pairs.append((i,p,q,rate,ok,1/(K+m)*(1/m-1/(2*(K+m)+m))))
  out.append(pairs)
 return out
def evaluate(M,X,c,pre):
 Y=X.copy();Y[:,M.i0]-=c
 # actual drift (physical continuous untamed), not finite-step update
 B=M.drift_defect(X[None])[0]-M.q[0,0]*X
 D=B+(M.K+m)*Y
 allr=[]
 for pairs in pre:
  rr=[]
  for i,p,q,rate,ok,lin in pairs:
   rows=[]
   for high in (False,True):
    if high:pp=p[ok];qq=q[ok];w=rate[ok];l=0.
    else:pp=p;qq=q;w=rate;l=lin
    E=.5*np.sum(Y[:,pp]*Y[:,qq],axis=-1);F=(Y[:,i]*E).real
    dpsi=(.5*D[:,i]*np.sum(w*Y[:,pp]*Y[:,qq],axis=-1)+Y[:,i]*np.sum(w*D[:,pp]*Y[:,qq],axis=-1)+l*D[:,M.i0]).real
    rows.append(np.stack([F,dpsi,abs(Y[:,i])**2,abs(E)**2,Y[:,M.i0].real],axis=-1))
   rr.append(np.stack(rows,axis=-2))
  allr.append(np.mean(rr,axis=0))
 return np.stack(allr,axis=-3)
def calc(A): # chain, K, variant, values
 z=A.mean(0);F,C,v,E,mu=np.moveaxis(z,-1,0)
 F0=F.copy();C0=C.copy();EV=E.copy()
 F0[:,0]-=mu[:,0]*v[:,0];C0[:,0]-=mu[:,0]*v[:,0]
 EV[:,0]+=mu[:,0]**2*v[:,0]-2*mu[:,0]*F[:,0]
 hyb=F0.copy();hyb[:,0]=F0[:,0]-F0[:,1]+C0[:,1];hyb[:,1]=C0[:,1]
 return np.stack([F0,C0,EV,F0/EV,C0/EV,hyb,hyb/EV],axis=-1)
def main():
 rows=[]
 for R in (3,4,5):
  M=FieldStrang(R,*PARAM[R],H).model;pre=setup(M);data=[];hashes=[]
  for seed in SEEDS[R]:
   f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];hashes.append(rec['sha256']);data.append(np.load(f)['snapshots'])
  for n,seed in enumerate(SEEDS[R]):
   for lev in (0,1):
    c=data[1-n][lev,...,M.i0].real.mean();X=data[n][lev];flat=X.reshape(-1,M.N);part=[]
    for i in range(0,len(flat),24):part.append(evaluate(M,flat[i:i+24],c,pre))
    vals=np.concatenate(part).reshape(X.shape[:2]+(3,2,5))
    A=vals.mean(0);point=calc(A);j=np.array([calc(np.delete(A,k,axis=0))for k in range(len(A))]);se=np.sqrt((len(A)-1)*((j-j.mean(0))**2).mean(0))
    row=dict(R=R,root=seed,level=['coarse','fine'][lev],cross_root_center=float(c),point=point.tolist(),chain_jackknife_SE=se.tolist(),raw_sha256=hashes[n]);rows.append(row);print(R,seed,lev,point[:,:,3:].tolist(),flush=True)
  (P/'STATIC_PHYSICAL_ENERGY_MATCHING_DIAGNOSTIC.json').write_text(json.dumps(dict(scope='existing approved unordered actual finite-step static full-field only; centered and instantaneous-zero-removed energy, full orbit averages and frozen Gaussian Poisson control; not population or RG',shells=[9,18,45],variants=['centered mean','remove instantaneous zero mode'],columns=['raw covariance','Poisson covariance','raw energy variance','raw p proxy','Poisson p proxy','hybrid covariance','hybrid p proxy'],rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
