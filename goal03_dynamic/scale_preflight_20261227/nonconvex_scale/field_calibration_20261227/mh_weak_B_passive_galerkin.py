"""Original passive MH one-time B triad linear-response development.
All inputs are static mathematical Gaussian cubature pairs (no acquired physical trajectories).
"""
from mh_augmented_direction_covariance import W,K,Q,ix,h,n,N,cells
import numpy as np, json, math
from pathlib import Path
from scipy.stats import qmc
from scipy.special import ndtri
from scipy.linalg import eigh
from collections import defaultdict
HERE=Path(__file__).parent
Wtuple=[tuple(p) for p in W]
groups=defaultdict(list)
for i,p in enumerate(W):
 for j,q in enumerate(W):
  r=tuple(-p-q)
  if r not in ix:continue
  k=ix[r];key=tuple(sorted([int(K[i]//9),int(K[j]//9),int(K[k]//9)]))
  groups[key].append((i,j,k))
keys=sorted(groups);triples=np.array([t for key in keys for t in groups[key]])
starts=np.cumsum([0]+[len(groups[k]) for k in keys[:-1]]);counts=np.array([len(groups[k])for k in keys])
i,j,k=triples.T
assert (1,2,5) in keys
Bidx=1+keys.index((1,2,5))
def realvec(v):
 z=np.empty((len(v),123),complex);z[:,61]=v[:,0];z[:,62:]=(v[:,1::2]+1j*v[:,2::2])/np.sqrt(2);z[:,:61]=z[:,62:][:,::-1].conj();return z
def field(X):
 z=np.zeros((len(X),n,n,n),complex);z[:,cells[0],cells[1],cells[2]]=X
 return (np.fft.ifftn(z,axes=(1,2,3))*N).real
def proj(A):return (np.fft.fftn(A,axes=(1,2,3))/N)[:,cells[0],cells[1],cells[2]]
def model(X):
 Y=field(X);G=Q[None]*X+proj(Y**3)/6;f=.02*proj(sum(field(3j*W[None,:,a]*X)**2 for a in range(3)))
 U=.5*np.sum(Q[None]*abs(X)**2,axis=1)+np.mean(Y**4,axis=(1,2,3))/24
 return G,f,U,np.mean(Y**4,axis=(1,2,3))
def features(X):
 Z=X*np.sqrt(Q+.7)[None]
 F=np.add.reduceat((Z[:,i]*Z[:,j]*Z[:,k]).real,starts,axis=1)/counts
 B=np.column_stack((Z[:,61].real,F))
 # odd degree-5 enrichment from three radial invariants with nonidentical shell support.
 r=np.sum(abs(X)**2,axis=1);r0=abs(X[:,61])**2;rh=np.sum(abs(X[:,K>=45])**2,axis=1)
 return np.column_stack((B,B*r[:,None],B*r0[:,None],B*rh[:,None]))
def run(root,lg,a):
 # q0 Gaussian mathematical conditioning with all 123 coordinates retained.
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg))
 mm=dd=bb=None;sw=sw2=0.;ar=0.
 for st in range(0,len(Z),32):
  zz=Z[st:st+32];x=realvec(zz[:,:123])/np.sqrt(Q+a)[None];G,f,U,quart=model(x)
  y=x-h*G+math.sqrt(2*h)*realvec(zz[:,123:]);Gy,fy,Uy,_=model(y)
  loga=U-Uy-np.sum(abs(x-y+h*Gy)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h)
  alpha=np.exp(np.minimum(0.,loga))
  tf=.5*np.sum((f.conj()*(y-x+h*G)).real,axis=1);tr=.5*np.sum((fy.conj()*(x-y+h*Gy)).real,axis=1)
  w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24)
  fx=features(x);fy=features(y);df=fy-fx;wa=w*alpha/2
  m=fx.T@((w-wa)[:,None]*fx)+fy.T@(wa[:,None]*fy);d=df.T@(wa[:,None]*df);b=df.T@(wa*(tf-tr))
  mm=m if mm is None else mm+m;dd=d if dd is None else dd+d;bb=b if bb is None else bb+b
  sw+=sum(w);sw2+=sum(w*w);ar+=w@alpha
 mm/=sw;dd/=sw;bb/=sw
 rows=[];width=len(keys)+1
 for num in (width,2*width,4*width):
  M=mm[:num,:num];D=dd[:num,:num];b=bb[:num];sv,U=eigh(M);keep=sv>max(sv)*1e-9
  # Mass whitening, symmetric Dirichlet operator with exact sample-wise 0<=D<=2M.
  V=U[:,keep]/np.sqrt(sv[keep]);lam,E=eigh(V.T@D@V);assert lam.min()>-1e-8 and lam.max()<2+1e-8
  c=E.T@V.T@b;obs=E.T@V.T@M[:,Bidx];lam=np.maximum(lam,0.);rho=1-lam
  def hs(t):return np.array([sum(r**j for j in range(t))for r in rho])
  late=obs@(hs(64)*c);early=obs@(hs(48)*c);inc=late-early;initial=obs@c
  # Undo normalization for B cubic per triad. Orbit sum average equals single camera by actual symmetry.
  s=math.sqrt((Q[ix[(1,0,0)]]+.7)*(Q[ix[(1,1,0)]]+.7)*(Q[ix[(2,1,0)]]+.7))
  rows.append(dict(basis=num,kept=int(sum(keep)),lambda_min=float(lam.min()),lambda_max=float(lam.max()),C_B_early=early/s,C_B_late=late/s,C_B_difference=inc/s,C_B_one_step_source=initial/s,prepared_h_L2=float(np.linalg.norm(hs(64)*c)),gram_cond=float(sv[-1]/sv[keep][0])))
 return dict(root=root,nodes=2**lg,shift=a,ESS=sw*sw/sw2,acceptance=ar/sw,M_trace=float(np.trace(mm)),rows=rows)
if __name__=='__main__':
 data=[]
 for root,lg,a in ((8351,11,.7),(8352,11,.7),(8351,12,.7),(8352,12,.7),(8353,12,1.0)):
  v=run(root,lg,a);data.append(v);print(json.dumps(v),flush=True);(HERE/'MH_WEAK_B_PASSIVE_GALERKIN.json').write_text(json.dumps(dict(scope="mathematical Gaussian static pair cubature, actual discrete MH kernel and Gibbs weight, no physical trajectories and no strict population coefficient certificate",triad_groups=len(keys),B_key=[1,2,5],runs=data),indent=2)+'\n')
