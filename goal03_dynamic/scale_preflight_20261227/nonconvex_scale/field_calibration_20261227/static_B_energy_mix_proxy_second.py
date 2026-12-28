"""Orbit averaged static p proxy, second generic generator control fitted
against variance on other root only. Same original unordered diagnostic.
Deterministic FFT derivative fixture; no physical sampling/arrow."""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,NOISE,drift
from static_neutral_skew_second_control import drift_derivative
from static_finite_gap_primal_dual import evaluate_gap,S
from scipy.fft import fftn
from pathlib import Path
from itertools import permutations,product
import numpy as np,hashlib,json
P=Path(__file__).parent
def geometry(M,ps):
 # all indices are signed so product triple charge neutral
 ids=np.array([[M.idx[tuple(-v for v in p)] if k==0 else M.idx[p] for k,p in enumerate(ro)]for ro in ps]);return ids
def parts(M,X,B,ids):
 K=M.K[ids];rate=K+float(M.m[0]);assert np.allclose(rate,rate[0]);z=X[:,ids];b=B[:,ids];dp=b+z*rate
 LBall=drift_derivative(M,X,B)-M.u*M.N*X;ldp=LBall[:,ids]+rate*b
 FF=M.field(X);sq=fftn(FF*FF,axes=(-3,-2,-1))/M.P**3
 R=np.zeros(z.shape[:2],complex);LR=np.zeros_like(R)
 for j in range(3):
  rem=[q for q in range(3)if q!=j];a,c=rem;R+=dp[:,:,j]*z[:,:,a]*z[:,:,c]
  LR+=ldp[:,:,j]*z[:,:,a]*z[:,:,c]+dp[:,:,j]*(b[:,:,a]*z[:,:,c]+z[:,:,a]*b[:,:,c])
  for l,k in ((a,c),(c,a)):
   # ∂_{X_{−q_l}} ΔP_{q_j}, q_j+q_l=−q_k
   qneg=M.keys[ids[:,j]]+M.keys[ids[:,l]];negind=M.N-1-ids[:,k];assert np.array_equal(qneg,M.keys[negind])
   mod=qneg%M.P;qc=sq[:,mod[:,0],mod[:,1],mod[:,2]]
   jac=M.g*(K[:,l]+K[:,k]-K[:,j])*X[:,negind]-M.u*qc/2
   LR+=2*jac*z[:,:,k]
 return z.prod(axis=-1).real,R.real,LR.real
def fixture():
 M=FieldStrang(3,*PARAM[3],H).model;W=M.keys;X=(.014*np.cos(M.K*.19)+1j*.01*np.sin(W@np.array([.17,.29,.43])))[None];B=drift(M,X);ids=geometry(M,[CAM['B']]);p,r,l=parts(M,X,B,ids)
 old,_=evaluate_gap(M,X,B,'B');z=old[:,3,:]*np.prod(S);err=np.max(abs(z-np.stack([p[:,0],r[:,0],l[:,0]],axis=-1)));assert err<1e-8,(err,z,p,r,l)
 print('fixture',err,flush=True);return float(err)
def run():
 fix=fixture();allrows=[]
 for R in (3,4,5):
  M=FieldStrang(R,*PARAM[R],H).model;ps=CAM['B'];rot=set(tuple(tuple(sig[j]*k[perm[j]]for j in range(3))for k in ps)for perm in permutations(range(3))for sig in product((-1,1),repeat=3));assert len(rot)==24;ids=geometry(M,sorted(rot));k0=M.K[ids[0]];rate=k0+float(M.m[0]);omega=rate.sum();noise=np.array([NOISE[int(k)]for k in k0]);buf=[];shas=[]
  for seed in SEEDS[R]:
   f=P/f'R{R}_static_drift_{seed}_snapshots.npz';receipt=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==receipt['sha256'];shas.append(receipt['sha256'])
   arr=np.load(f)['snapshots'];flat=arr.reshape(-1,M.N);pieces=[]
   for j in range(0,len(flat),8):
    X=flat[j:j+8];p,r,l=parts(M,X,drift(M,X),ids);pieces.append(np.stack([p.mean(1),r.mean(1)/omega,l.mean(1)/omega],axis=1))
   z=np.concatenate(pieces).reshape(arr.shape[:-1]+(3,));power=(abs(arr[...,ids])**2).mean(axis=-2);buf.append((z,power))
  for j,seed in enumerate(SEEDS[R]):
   z0,_=buf[1-j];tr=z0[1].reshape(-1,3);r0=tr[:,1]-tr[:,1].mean();l0=tr[:,2]-tr[:,2].mean();c=float(np.dot(r0,l0)/np.dot(l0,l0))
   z,pow0=buf[j];N=z.shape[2]
   for lev in range(2):
    m2=z[lev,:,:,1]-c*z[lev,:,:,2]
    def stat(sel):
     y=z[lev,:,sel,:].mean(axis=(0,1));v=m2[:,sel].mean();norm=np.sqrt(np.prod(pow0[lev,:,sel,:].mean((0,1))+noise))
     return np.array([y[0]/norm,y[1]/norm,v/norm])
    ix=np.arange(N);v=stat(ix);jk=np.stack([stat(ix[ix!=k])for k in ix]);se=np.sqrt((N-1)*np.mean((jk-jk.mean(0))**2,axis=0))
    row=dict(R=R,seed=seed,trained_on=SEEDS[R][1-j],level=['coarse','fine'][lev],coefficient=c,point=v.tolist(),chain_jackknife_SE=se.tolist(),first_over_second_var=float(z[lev,:,:,1].var()/m2.var()),raw_sha256=shas[j]);allrows.append(row);print(row,flush=True)
  (P/'STATIC_B_ENERGY_MIX_PROXY_SECOND.json').write_text(json.dumps(dict(scope='same original B equal-time p proxy orbit average, cross-root generator control variance-only, old approved unordered active diagnostic; not population proof',fixture_max_error=fix,columns=['raw','first_control','second_control'],rows=allrows),indent=2)+'\n')
if __name__=='__main__':run()
