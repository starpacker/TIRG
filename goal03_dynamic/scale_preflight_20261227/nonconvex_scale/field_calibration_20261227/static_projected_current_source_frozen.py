"""Score-free finite-dimensional lower variational diagnostics for exact
short-gap coefficient. Existing authorized unordered full-state snapshots only.
No new data; cross-root exploratory, no strict population or Gate D."""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,CAM,drift
from static_transverse_characteristic_witness import S,G,D,ns,orbit
from pathlib import Path
from itertools import product
import sympy as sy,numpy as np,json,hashlib,math
P=Path(__file__).parent
x=sy.symbols('x:6',real=True);z=[x[2*i]+sy.I*x[2*i+1]for i in range(3)];rr=[x[2*i]**2+x[2*i+1]**2 for i in range(3)]
def noise_average(e):
 p=sy.Poly(sy.expand(e),*x);out=0
 for powers,c in p.terms():
  v=c
  for j,n in enumerate(powers):
   v*=sum(sy.binomial(n,2*k)*math.prod(range(1,2*k,2))*(G[j//2]/5)**k*x[j]**(n-2*k)for k in range(n//2+1))
  out+=v
 return sy.expand(out)
def setup(cam):
 n=ns[cam];k=abs(np.array(n));C=sy.expand(sy.re(sy.prod((z[i]if n[i]>0 else sy.conjugate(z[i]))**int(k[i])for i in range(3))))
 W=[];Wt=[];names=[]
 for i in range(3):
  w=[sy.S(0)]*6
  for j in (2*i,2*i+1):w[j]=sy.diff(C,x[j])
  W.append(w);Wt.append(w);names.append('phase_'+str(i))
 for i,j in ((0,1),(0,2),(1,2)):
  w=[sy.S(0)]*6;t=w.copy()
  for k0 in [2*i,2*i+1]:w[k0]=-2*x[k0]*rr[j];t[k0]=-2*x[k0]*(rr[j]-2*G[j]/5)
  for k0 in [2*j,2*j+1]:w[k0]=2*x[k0]*rr[i];t[k0]=2*x[k0]*(rr[i]-2*G[i]/5)
  W.append(w);Wt.append(t);names.append(f'radial_{i}{j}')
 div=[sum(D[k//2]*sy.diff(w[k],x[k])for k in range(6))for w in W]
 poly=[C]+rr+[rr[i]*rr[j]for i,j in ((0,1),(0,2),(1,2))]
 grad=[sy.diff(f,v)for f in poly for v in x];lap=[sum(D[j//2]*sy.diff(f,x[j],2)for j in range(6))for f in poly]
 grams=[];pairs=[]
 for i in range(6):
  for j in range(i,6):
   grams.append(noise_average(sum(G[k//2]*Wt[i][k]*Wt[j][k]for k in range(6))));pairs.append((i,j))
 return dict(names=names,pairs=pairs,W=sy.lambdify(x,sum(W,[])+div,modules='numpy',cse=True),ctl=sy.lambdify(x,grad+lap,modules='numpy',cse=True),gram=sy.lambdify(x,grams,modules='numpy',cse=True))
def pack(f,X):return np.stack([np.broadcast_to(v,(len(X),))for v in f(*X.T)],axis=-1)
def evaluate(M,X,B,cam,pre,op):
 ids,_=pre
 z=(X[:,ids]/S).reshape(-1,3);b=(B[:,ids]/S).reshape(-1,3);zz=np.stack([z.real,z.imag],axis=-1).reshape(-1,6);bb=np.stack([b.real,b.imag],axis=-1).reshape(-1,6)
 v=pack(op['W'],zz);W=v[:,:36].reshape(-1,6,6);raw=np.einsum('nki,ni->nk',W,bb)+v[:,36:]
 c=pack(op['ctl'],zz);L=np.einsum('nki,ni->nk',c[:,:42].reshape(-1,7,6),bb)+c[:,42:]
 g=pack(op['gram'],zz);gmat=np.zeros((len(zz),6,6))
 for i,(p,q)in enumerate(op['pairs']):gmat[:,p,q]=gmat[:,q,p]=g[:,i]
 return raw.reshape(len(X),-1,6).mean(1),L.reshape(len(X),-1,7).mean(1),gmat.reshape(len(X),-1,6,6).mean(1)
def fit(raw,ctl):
 y=raw.reshape(-1,6);C=ctl.reshape(-1,7);out=[]
 for i in range(6):
  # phase control closure; radial controls r_i,r_j,r_i*r_j. No response direction sign screening.
  ix=[0]if i<3 else [[1,2,4],[1,3,5],[2,3,6]][i-3]
  x=C[:,ix];x=x-x.mean(0);z=y[:,i]-y[:,i].mean();s=np.maximum(np.sqrt((x*x).mean(0)),1e-18);xx=x/s
  a=np.linalg.solve(xx.T@xx+1e-4*len(xx)*np.eye(len(s)),xx.T@z)/s;w=np.zeros(7);w[ix]=a;out.append(w)
 return np.array(out)
def evaluate_panel(r,L,G,coe,train_direction=None):
 y=r-np.einsum('csi,ki->csk',L,coe)
 m=y.mean((0,1));g=G.mean((0,1));diag=np.maximum(np.diag(g),1e-30)
 indiv=m*m/diag
 if train_direction is None:return m,g
 score=[]
 for sl,d in train_direction:
  score.append(float(2*d@m[sl]-d@g[np.ix_(sl,sl)]@d))
 return m,g,indiv,score
def main():
 ops={c:setup(c)for c in CAM};rows=[];source=json.load(open(P/"PROJECTED_CURRENT_SOURCE_DIRECTIONS.json"))["rows"]
 for R in (3,4,5):
  M=FieldStrang(R,*PARAM[R],H).model;pre={cam:orbit(M,cam)for cam in CAM};raw=[];shas=[]
  for seed in SEEDS[R]:
   f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];shas.append(rec['sha256']);d=np.load(f)['snapshots'];alllev=[]
   for lev in (0,1):
    X=d[lev];flat=X.reshape(-1,M.N);part={cam:[]for cam in CAM}
    for j in range(0,len(flat),16):
     Y=flat[j:j+16];B=drift(M,Y)
     for cam in CAM:part[cam].append(evaluate(M,Y,B,cam,pre[cam],ops[cam]))
    alllev.append({cam:tuple(np.concatenate([v[k]for v in part[cam]]).reshape(X.shape[:2]+vshape).swapaxes(0,1)for k,vshape in enumerate(((6,),(7,),(6,6))))for cam in CAM})
   raw.append(alllev)
  # directions trained other root using nominal Gram, evaluated held root. Penalty regularizer preserves finite bound.
  for i,seed in enumerate(SEEDS[R]):
   for cam in CAM:
    r,l,g=raw[1-i][1][cam];coe=fit(r,l);tm,tg=evaluate_panel(r,l,g,coe);slices=[np.arange(6)]if cam=='A'else [np.arange(3),np.arange(3,6)]
    dirs=[]
    for source_dir in source[cam]["dirs"]:
     sl=np.array(source_dir["ids"]);scale=(5/R)**(.5 if cam=="B" and sl[0]==0 else 1.)
     dirs.append((sl,np.array(source_dir["w"])*scale))
    for lev in (0,1):
     a=raw[i][lev][cam];m,g,indiv,score=evaluate_panel(*a,coe,dirs)
     jk=[evaluate_panel(*(np.delete(v,k,axis=0)for v in a),coe,dirs)[3]for k in range(a[0].shape[0])];j=np.array(jk);se=np.sqrt((len(j)-1)*((j-j.mean(0))**2).mean(0))
     row=dict(R=R,seed=seed,level=['coarse','fine'][lev],camera=cam,raw_sha256=shas[i],names=ops[cam]['names'],current_means=m.tolist(),mean_noise_gram=g.tolist(),indiv_coefficient_lower_diagnostic=(20*indiv).tolist(),source_frozen_variational_coefficient_diagnostic=(20*np.array(score)).tolist(),chain_SE=(20*se).tolist(),directions=[dict(ids=sl.tolist(),w=w.tolist())for sl,w in dirs]);rows.append(row);print(R,seed,lev,cam,row['source_frozen_variational_coefficient_diagnostic'],flush=True)
  (P/'STATIC_PROJECTED_CURRENT_SOURCE_FROZEN.json').write_text(json.dumps(dict(scope='old approved unordered finite-step actual static full fields, exact mean-noise deconvolved polynomial vector tests, source geometry fixed, source-only Gaussian direction frozen; other-root variance-only controls; score-free variational coefficient on true stationary would be lower bound; no strict population or fixed gap',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
