"""Forward-only second-order Duhamel remainder diagnostic for the frozen B
transverse first-gap witness (endpoint 1). Old unordered states only."""
from static_transverse_characteristic_witness import S,G,D,LAM,MENU
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,CAM,jac_col
from pathlib import Path
from scipy.fft import fftn
import numpy as np,json,hashlib,math
P=Path(__file__).parent
def low(M,X):
 K=M.K
 Y,KY=M.field(np.stack([X,K*X]));sq,ab,cube=M.modes(np.stack([Y*Y,Y*KY,Y**3]))
 b=-(K+float(M.rs[0]))*X-M.u*cube/6+M.g*(ab-.5*K*sq);b[:,M.i0]+=M.hs[0]
 B,KB=M.field(np.stack([b,b*K]))
 Lb=-(K+float(M.rs[0]))*b-M.u/2*M.modes(Y*Y*B)+M.g*(M.modes(B*KY+Y*KB)-K*M.modes(Y*B))-M.u*M.N*X
 Lb[:,M.i0]+=2*M.g*K.sum()
 ids=[M.idx[k]for k in CAM['B']]
 to=lambda z:np.stack([z.real,z.imag],axis=-1).reshape(len(z),6)
 bb=to(b[:,ids]/S);ll=to(Lb[:,ids]/S);sqfull=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
 J=[]
 for j,k in enumerate(CAM['B']):
  jp=jac_col(M,X,sqfull,k)[:,ids];jm=jac_col(M,X,sqfull,tuple(-v for v in k))[:,ids]
  J.append(to(S[j]*(jp+jm)/S));J.append(to(1j*S[j]*(jp-jm)/S))
 return bb,ll,np.stack(J,axis=-1)
def powers(a,b,pose):
 # L(M_a L M_b) absolute value squared. diffusion diagonal D in O coords.
 bb,ll,J=pose;c=a+b;dd=np.repeat(D,2)
 uc=1j*(bb@c)-np.dot(c*dd,c);ub=1j*(bb@b)-np.dot(b*dd,b)
 v=uc*ub+1j*(ll@b)-2*np.einsum('i,nij,j->n',b,J,c*dd)
 return np.mean(abs(v)**2)
def allcoef(menu,scale):
 coeffs=[]
 for item in menu['terms']:
  k=np.array(item['k'])*LAM;idx=2*menu['endpoint']+item['component'];ell=menu['ell']*scale
  for sign in (-1,1):
   gamma=np.broadcast_to(k/5,(5,6)).copy();gamma[:,idx]+=sign*np.arange(-2,3)*ell
   atten=math.exp(-.5*np.sum(gamma**2*np.repeat(G,2)))
   weight=abs(complex(item['coefficient_real'],item['coefficient_imag']))*atten/(2*menu['normalizer'])
   # F-reversed contrast has same coefficients norms under ± sign grouping. Compute forward and reverse explicitly for conservatism.
   for g in (gamma,gamma[::-1]):
    for r in range(4):
     b=g[r+1:].sum(0);a=np.zeros(6);coeffs.append((a,b,weight*.5))
     for s in range(r):
      a=g[s+1:r+1].sum(0);coeffs.append((a,b,weight))
 # combine exactly equal parameters
 z={}
 for a,b,w in coeffs:
  k=tuple(np.round(np.r_[a,b],14));z[k]=z.get(k,0)+w
 return [(np.array(k[:6]),np.array(k[6:]),w)for k,w in z.items()]
def run():
 menu=next(x for x in MENU['B']if x['endpoint']==1);rows=[];C={sc:allcoef(menu,sc)for sc in (1.,.25)}
 for R in (3,4,5):
  M=FieldStrang(R,*PARAM[R],H).model
  for seed in SEEDS[R]:
   f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];X=np.load(f)['snapshots'][1]
   flat=X.reshape(-1,M.N);poses=[low(M,flat[i:i+24])for i in range(0,len(flat),24)];pose=tuple(np.concatenate([p[j]for p in poses])for j in range(3))
   for sc in C:
    vals=[(powers(a,b,pose),w)for a,b,w in C[sc]];coef=sum(w*math.sqrt(v)for v,w in vals)
    row=dict(R=R,seed=seed,scale=sc,term_count=len(vals),raw_sha256=rec['sha256'],second_order_nominal_remainder_coefficient=coef,at_h004=H**2*coef,h004_contrast_first_derivative_scaling=sc*math.exp((1-sc**2)/2));rows.append(row);print(row,flush=True)
  (P/'STATIC_TRANSVERSE_REMAINDER_PROBE.json').write_text(json.dumps(dict(scope='nominal exact-forward-generator second-order Duhamel remainder moment evaluation on approved unordered finite-step static samples; no population bound or fixed-gap claim',rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
