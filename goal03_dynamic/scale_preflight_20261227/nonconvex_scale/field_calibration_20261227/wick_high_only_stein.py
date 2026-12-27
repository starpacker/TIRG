"""High-only reference OU Stein comparison for cube cutoff.
Exact Gaussian integration on high variables; low variables remain true actual.
No frozen-high dynamics or assumption actual conditional law Gaussian.
"""
from static_wick_high_corrector import prep,sha,HERE
from wick_corrector_square_stein import setup,gaussian_square
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
from numpy.polynomial.legendre import leggauss
import numpy as np,json
def setup_cube(M):
 pr=prep(M);i,j,I,J,Kk,ip=[pr[z]for z in ('i','j','I','J','K','ip')]
 K=M.K;k=M.keys;C=1/(K+M.m[0]);lam=M.kap
 # Cube lies inside physical UV sphere: component cutoff sqrt(18), sqrt(3*18)<9.
 low=np.max(abs(k),axis=1)*3/M.kap<np.sqrt(18.)
 assert low[ip]
 m2=~(low[i]&low[j]);m3=~(low[I]&low[J]&low[Kk]);mc=~low
 den2=lam+K[i]+K[j]+2*M.m[0];den3=lam+K[I]+K[J]+K[Kk]+3*M.m[0];denc=lam+2*K+K[ip]+3*M.m[0]
 W=-9*M.g*np.sum(k[i]*k[j],axis=1)*m2/den2
 T=(-M.u/6)*m3/den3
 ctr=(-M.u/6)*mc/denc
 pr['W2'][:,2]=W;pr['W3'][:,2]=T;pr['linear'][2]=-3*np.dot(ctr,C)
 p=setup(M,pr);p['ctr']=ctr;p['lin']=pr['linear'][2]
 # positive reference variance at full Gaussian reference
 ref=2*np.sum(W*W*C[i]*C[j])+6*np.sum(T*T*C[I]*C[J]*C[Kk])
 # high-only fading; slowest high damping physically fixed.
 tmax=10/(K[~low].min()+M.m[0]);nodes,w=leggauss(12);ts=(nodes+1)*tmax/2;ws=w*tmax/2
 cfg=[]
 for t,wt in zip(ts,ws):
  A=np.ones(M.N);A[~low]=np.exp(-(K[~low]+M.m[0])*t)
  V=C*(1-A*A);cfg.append((A,V,wt))
 return p,low,cfg,ref
def batch(M,X,p,low,cfg,ref):
 b=drift(M,X);B0=-(M.K+M.m[0])*X;B=b-B0;zero=np.zeros(M.N);Dlow=2*low.astype(float);Vinf=p['C']*(~low)
 f=gaussian_square(M,X,zero,np.zeros_like(X),zero,p)[0]
 finf,Linf=gaussian_square(M,X*low,Vinf,b*low,Dlow,p)
 bh=[];ll=[];l0=[]
 for A,V,w in cfg:
  Z=X*A
  _,BH=gaussian_square(M,Z,V,A*B*(~low),zero,p)
  _,LL=gaussian_square(M,Z,V,b*low,Dlow,p)
  _,L0=gaussian_square(M,Z,V,A*B0*(~low),2*A*A*(~low),p)
  bh.append(w*BH);ll.append(w*(LL-Linf));l0.append(w*L0)
 bh=np.sum(bh,0);ll=np.sum(ll,0);l0=np.sum(l0,0)
 e0=f-finf+l0
 # Actual stationarity identity E[f-finf]=E[BH+LL+e0].
 # Corresponding true generator defect = BH+LL+l0 = ∫L(Q_t f-finf).
 defect=bh+ll+l0
 return np.column_stack([f,finf,np.full(len(X),ref),bh,ll,abs(bh),abs(ll),e0,abs(e0),defect,Linf])/NOISE[9]
def check():
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;p,low,cfg,ref=setup_cube(M)
 k=np.arange(M.N)-M.i0;X=(.04*np.cos(k)+.03j*np.sin(k))[None];zero=np.zeros(M.N)
 # Reference mean of high Wick eta is exactly zero for all low states.
 V=p['C']*(~low);Z=X*low;i,j,I,J,K,W,T,ip=[p[z]for z in ('i','j','I','J','K','W','T','ip')]
 lc=p['lin']+3*np.dot(p['ctr'],V)
 mean=(Z[:,i]*Z[:,j])@W+(Z[:,I]*Z[:,J]*Z[:,K])@T+lc*Z[:,ip]
 assert abs(mean).max()<1e-12
 # Full reference norm exactly agrees Wick orthogonality.
 f=gaussian_square(M,np.zeros_like(X),p['C'],np.zeros_like(X),zero,p)[0]
 assert abs(f[0]-ref)<1e-12
 print('high-only cube conditional mean and reference norm check',float(abs(mean).max()),float(abs(f[0]-ref)),flush=True)
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;p,low,cfg,ref=setup_cube(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  src=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(src)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(src)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    X=arr[l,::15,c,:];z=[batch(M,X[j:j+3],p,low,cfg,ref)for j in range(0,len(X),3)]
    chains.append(np.concatenate(z).mean(0))
   levels.append(chains)
  roots.append(levels)
 x=np.array(roots).transpose(1,0,2,3).reshape(2,2*N,-1);a=x.mean(1);jk=np.array([np.delete(x,j,axis=1).mean(1)for j in range(2*N)]);se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
 out=dict(scope='actual static high-only reference OU Stein comparison over cube; fixed subset, not true conditional reference equality; no dynamics',R=R,kappa=M.kap,raw_sha256=shas,low_cube_component_physical=np.sqrt(18.),nlow=int(low.sum()),snapshot_stride=15,columns=['actual_norm2','reference_high_only_norm2','full_reference_norm2','BH_signed_integral','LL_centered_signed_integral','BH_absolute_integral','LL_absolute_integral','reference_inverse_defect','abs_reference_inverse_defect','true_stationarity_defect','low_generator_limit_defect'],root_chain_points=x.tolist(),point=a.tolist(),chain_jackknife_SE=se.tolist())
 (HERE/f'R{R}_static_wick_high_only_stein.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine',a[1].tolist(),'SE',se[1].tolist(),flush=True)
if __name__=='__main__':
 check()
 for R in PARAM:run(R)
