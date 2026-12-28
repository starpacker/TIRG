"""Frozen bounded five-frame short-gap transverse witnesses on prior unordered
static full fields only. No arrow movies, no actual gap experiment, no new data.
All basis choices from original camera charge closure and previous source-only λ.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,CAM,drift
from pathlib import Path
from itertools import permutations,product
from collections import defaultdict
import numpy as np,json,hashlib,math
P=Path(__file__).parent
S=np.array([float.fromhex(x)for x in ["0x1.2771bc035bf73p-2","0x1.bdf34c773ccd3p-3","0x1.272bc569b6fc7p-3"]])
noise=np.array([float.fromhex(x)for x in ["0x1.87fd7bd2dede0p-11","0x1.cbafda5a97815p-12","0x1.d50bdff40cc1bp-13"]])
G=noise/(2*S*S);D=1/(2*S*S);LAM=.75;ns={'A':[1,2,1],'B':[-1,1,1]}
# Fourier coefficients of sin-surrogate complex charge products, exact integer support.
def add(a,b):d=defaultdict(complex,a)
def mul(a,b):
 d=defaultdict(complex)
 for k,x in a.items():
  for l,y in b.items():d[tuple(i+j for i,j in zip(k,l))]+=x*y
 return {k:x for k,x in d.items()if abs(x)>1e-14}
def coeff(cam,i):
 n=ns[cam];out={(0,)*6:1.+0j}
 for j in range(3):
  if j==i:continue
  z=defaultdict(complex)
  for s in [-1,1]:
   k=[0]*6;k[2*j]=s;z[tuple(k)]+=s/(2j)
   k=[0]*6;k[2*j+1]=s;z[tuple(k)]+=np.sign(n[j])*s/2
  for _ in range(abs(n[j])):out=mul(out,z)
 wx={};wy={}
 for k in set(out)|{tuple(-i for i in z)for z in out}:
  a=out.get(k,0);b=out.get(tuple(-i for i in k),0).conjugate();wx[k]=(a+b)/2;wy[k]=-np.sign(n[i])*(a-b)/(2j)
 B=0.;terms=[]
 for j,d in enumerate([wx,wy]):
  for k,c in d.items():
   if abs(c)<1e-14:continue
   assert k[2*i]==k[2*i+1]==0
   deconv=math.exp(LAM**2*np.sum(np.array(k)**2*np.repeat(G,2))/10)
   B+=abs(c)*deconv
   terms.append(dict(component=j,k=k,coefficient_real=c.real*deconv,coefficient_imag=c.imag*deconv))
 ell=1/math.sqrt(10*G[i]);factor=20*ell*math.exp(-.5)/B
 return dict(camera=cam,endpoint=i,lambda_=LAM,ell=ell,normalizer=B,contrast_derivative_factor=factor,terms=terms)
MENU={c:[coeff(c,i)for i in range(3)if abs(ns[c][i])==1]for c in ns}
def orbit(M,cam):
 W=set();m=np.array(CAM[cam])
 for per in permutations(range(3)):
  for s in product([-1,1],repeat=3):
   z=m[:,per]*s;W.add(tuple(tuple(p)for p in z))
 ids=np.array([[M.idx[p]for p in z]for z in sorted(W)])
 # exact symmetry average, each group action has same population mean; not additional observed frames.
 phase=np.exp(2j*math.pi*(np.array(list(product(range(6),repeat=2)))@m[:,:2].T)/6)
 return ids,phase
def evaluate(M,X,B,cam,pre):
 ids,phase=pre
 z=(X[:,ids]/S)*phase[None,None,:,:] if False else (X[:,ids]/S)[:,:,None,:]*phase[None,None,:,:]
 v=(B[:,ids]/S)[:,:,None,:]*phase[None,None,:,:]
 z=z.reshape(len(X),-1,3);v=v.reshape(len(X),-1,3)
 n=np.array(ns[cam]);k=abs(n);sg=np.sign(n)
 x=z.real;y=z.imag
 w=np.sin(LAM*x)+1j*sg*np.sin(LAM*y)
 xx=np.cos(LAM*x)*LAM;yy=1j*sg*np.cos(LAM*y)*LAM
 x2=-LAM**2*np.sin(LAM*x);y2=-1j*sg*LAM**2*np.sin(LAM*y)
 ww=np.where(n[None,None,:]>0,z,z.conj())
 lf=np.zeros(z.shape[:2]);lp=lf.copy();raw={}
 for i in range(3):
  other=np.arange(3)!=i;P=np.prod(w[:,:,other]**k[other],axis=2)
  u=k[i]*w[:,:,i]**(k[i]-1)*P
  lf+=(u*xx[:,:,i]).real*v[:,:,i].real+(u*yy[:,:,i]).real*v[:,:,i].imag
  lf+=D[i]*(u*(x2[:,:,i]+y2[:,:,i])).real
  if k[i]>1:
   uu=k[i]*(k[i]-1)*w[:,:,i]**(k[i]-2)*P
   lf+=D[i]*(uu*(xx[:,:,i]**2+yy[:,:,i]**2)).real
  Pp=np.prod(ww[:,:,other]**k[other],axis=2);up=k[i]*ww[:,:,i]**(k[i]-1)*Pp
  lp+=up.real*v[:,:,i].real+(1j*sg[i]*up).real*v[:,:,i].imag
  if k[i]==1:
   raw[i]=P.real*v[:,:,i].real-sg[i]*P.imag*v[:,:,i].imag
 return np.stack([np.stack([raw[x['endpoint']].mean(1),lf.mean(1),lp.mean(1)],axis=-1)for x in MENU[cam]],axis=-2)
def fit(a):
 y=a[...,0].reshape(-1,a.shape[-2]);X=a[...,1:].reshape(-1,a.shape[-2],2);coef=[]
 for i in range(y.shape[-1]):
  x=X[:,i,:];x-=x.mean(0);z=y[:,i]-y[:,i].mean();s=np.maximum(np.sqrt((x*x).mean(0)),1e-15);xx=x/s
  coef.append(np.linalg.solve(xx.T@xx+1e-5*len(xx)*np.eye(2),xx.T@z)/s)
 return np.array(coef)
def assess(a,coef,cam):
 y=a[...,0];v=y-(a[...,1:]*coef).sum(-1);mu=np.stack([y.mean(1),v.mean(1)],axis=-1).mean(0)
 return mu, y.var((0,1),ddof=1)/np.maximum(v.var((0,1),ddof=1),1e-30)
def main():
 # freeze the five bounded witnesses before any data read
 (P/'TRANSVERSE_CHARACTERISTIC_MENU.json').write_text(json.dumps(dict(scope='source geometry fixed before old static evaluation; λ=.75, actual frozen gains/noise; sin(reversal odd R) times exact deconvolved char of mean; no physical acquisition',gains=S.tolist(),real_noise=G.tolist(),menu=MENU),indent=2)+'\n')
 rows=[]
 for R in (3,4,5):
  M=FieldStrang(R,*PARAM[R],H).model;pre={cam:orbit(M,cam)for cam in CAM};raw=[];shas=[]
  for seed in SEEDS[R]:
   f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];shas.append(rec['sha256']);d=np.load(f)['snapshots'];alllev=[]
   for lev in (0,1):
    X=d[lev];flat=X.reshape(-1,M.N);part={cam:[]for cam in CAM}
    for j in range(0,len(flat),8):
     Y=flat[j:j+8];B=drift(M,Y)
     for cam in CAM:part[cam].append(evaluate(M,Y,B,cam,pre[cam]))
    alllev.append({cam:np.concatenate(part[cam]).reshape(X.shape[:2]+(len(MENU[cam]),3)).transpose(1,0,2,3)for cam in CAM})
   raw.append(alllev)
  for i,seed in enumerate(SEEDS[R]):
   for cam in CAM:
    c=fit(raw[1-i][1][cam].copy());fac=np.array([m['contrast_derivative_factor']for m in MENU[cam]])
    for lev in (0,1):
     a=raw[i][lev][cam];mu,vr=assess(a,c,cam);j=np.array([assess(np.delete(a,k,axis=0),c,cam)[0]for k in range(len(a))]);se=np.sqrt((len(a)-1)*((j-j.mean(0))**2).mean(0))
     row=dict(R=R,seed=seed,level=['coarse','fine'][lev],camera=cam,orbit_count=len(pre[cam][0]),translations=len(pre[cam][1]),raw_sha256=shas[i],endpoint=[v['endpoint']for v in MENU[cam]],coeff=c.tolist(),point_raw_and_control=mu.tolist(),chain_SE=se.tolist(),five_frame_forward_minus_reverse_derivative=(mu*fac[:,None]).tolist(),derivative_SE=(se*fac[:,None]).tolist(),variance_ratio=vr.tolist())
     rows.append(row);print(R,seed,lev,cam, row['five_frame_forward_minus_reverse_derivative'],flush=True)
  (P/'STATIC_TRANSVERSE_CHARACTERISTIC_WITNESS.json').write_text(json.dumps(dict(scope='existing approved unordered finite-step actual static full states; exact score-free first temporal derivative test, variance-only independent-root controls; nominal, not population or original h=.004',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
