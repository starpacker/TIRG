"""Actual low drift regression and centered low Stein leakage, static only."""
from wick_high_only_stein import setup_cube
from wick_corrector_square_stein import gaussian_square
from wick_square_gradient import grad_square
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
from pathlib import Path
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def low_features(M,X,low):
 z=X*low;Y=M.field(z);KY=M.field(z*M.K);sq=M.modes(Y*Y);cube=M.modes(Y**3);active=M.modes(Y*KY)-.5*M.K*sq
 x0=z[:,M.i0,None].real;ones=np.zeros_like(z);ones[:,M.i0]=1
 vals=[ones,z,sq,active,cube,z*x0,z*x0**2]
 for lo,hi in ((0,9),(9,18),(18,36),(36,10000)):
  mask=low&(M.K>=lo)&(M.K<hi)
  energy=.5*np.sum(abs(z[:,mask])**2,axis=1)
  vals.append(z*energy[:,None])
 return np.stack([f[:,low]for f in vals],2)
def lowgrad(M,X,pc,low,cfg):
 zero=np.zeros(M.N);Vinf=pc['C']*(~low);Dlow=2*low.astype(float)
 ginf=grad_square(M,X*low,Vinf,pc)
 _,dinf=gaussian_square(M,X*low,Vinf,np.zeros_like(X),Dlow,pc)
 gg=np.zeros_like(X);dd=np.zeros(len(X));absval=np.zeros(len(X))
 for A,V,w in cfg:
  Z=X*A;g=grad_square(M,Z,V,pc);gg+=w*(g-ginf)
  _,d=gaussian_square(M,Z,V,np.zeros_like(X),Dlow,pc);dd+=w*(d-dinf)
 return gg[:,low]/NOISE[9],dd/NOISE[9]
def fit_modes(F,Y,ridge=1e-7):
 # F: samples × low modes × features, complex coefficients necessarily real by reflection.
 out=[]
 for m in range(F.shape[1]):
  f=F[:,m];y=Y[:,m];sc=np.sqrt(np.mean(abs(f)**2,0));keep=sc>1e-12
  Z=f[:,keep]/sc[keep];G=(Z.conj().T@Z).real/len(y);rhs=(Z.conj().T@y).real/len(y)
  e,V=np.linalg.eigh((G+G.T)/2);use=e>max(e.max()*ridge,1e-12)
  c=np.zeros(f.shape[1]);c[keep]=((V[:,use]/e[use])@(V[:,use].T@rhs))/sc[keep];out.append(c)
 return np.stack(out)
def predict(F,c):return np.einsum('smf,mf->sm',F,c)
def concat(a):return {k:np.concatenate([v[k]for v in a])for k in a[0]}
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pc,low,cfg,ref=setup_cube(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  src=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(src)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(src)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    # Fit low drift on full static records; gradient of the Stein objective on fixed 1/15 subset.
    X=arr[l,:,c,:];f=[];b=[]
    for k in range(0,len(X),8):
     x=X[k:k+8];f.append(low_features(M,x,low));b.append(drift(M,x)[:,low])
    f=np.concatenate(f);b=np.concatenate(b)
    xs=X[::15];gs=[];ds=[]
    for j in range(0,len(xs),3):
     g,d=lowgrad(M,xs[j:j+3],pc,low,cfg);gs.append(g);ds.append(d)
    chains.append(dict(f=f,b=b,fs=f[::15],bs=b[::15],g=np.concatenate(gs),d=np.concatenate(ds)))
   levels.append(chains)
  roots.append(levels)
 def calc(skip=None):
  out=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    tr=concat(data[1-rr]);te=concat(data[rr])
    cb=fit_modes(tr['f'],tr['b']);cg=fit_modes(tr['fs'],tr['g'].conj(),ridge=1e-5)
    pb=predict(te['fs'],cb);pg=predict(te['fs'],cg).conj()
    db=te['bs']-pb;dg=te['g']-pg
    pair=lambda a,b:np.sum(a*b,axis=1).real
    raw=pair(te['bs'],te['g'])+te['d']
    mean=pair(pb,te['g'])+te['d']
    centered=pair(db,te['g'])
    both=pair(db,dg);miss=pair(db,pg)
    assert np.max(abs(raw-mean-centered))<1e-10
    assert np.max(abs(centered-both-miss))<1e-10
    v=np.column_stack([raw,mean,centered,both,miss,abs(raw),abs(mean),abs(centered),abs(both),abs(miss),np.sum(abs(te['bs'])**2,1),np.sum(abs(db)**2,1),np.sum(abs(dg)**2,1),np.sum(abs(te['g'])**2,1),np.sum(abs(pb)**2,1),np.sum(abs(pg)**2,1)])
    vals.append(v.mean(0))
   out.append(vals)
  return np.array(out)
 a=calc();jk=np.array([calc((r,c))for r in range(2)for c in range(N)]);avg=a.mean(1);jm=jk.mean(2);se=np.sqrt((len(jk)-1)/len(jk)*((jm-jm.mean(0))**2).sum(0))
 out=dict(scope='crossfit low drift and low gradient polynomial projections, not exact conditional means; same static archive, no acquisition',R=R,kappa=M.kap,raw_sha256=shas,low_cube_component_physical=np.sqrt(18.),nlow=int(low.sum()),gradient_snapshot_stride=15,columns=['raw_low_generator_leakage','predictable_drift_plus_diffusion','drift_centered','both_centered','drift_residual_times_predictable_gradient','abs_raw','abs_predictable','abs_drift_centered','abs_both_centered','abs_miss','full_low_b_norm2','residual_low_b_norm2','residual_grad_norm2','full_grad_norm2','predictable_b_norm2','predictable_grad_norm2'],root_points=a.tolist(),root_mean=avg.tolist(),chain_refit_jackknife_SE=se.tolist())
 (HERE/f'R{R}_static_low_centered_stein.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine',avg[1].tolist(),'SE',se[1].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
