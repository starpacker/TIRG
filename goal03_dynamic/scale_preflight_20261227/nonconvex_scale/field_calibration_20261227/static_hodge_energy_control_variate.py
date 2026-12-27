"""Cross-fitted exact-energy control variate for finite gradient projection.
No new paths. L F gradient controls have zero exact stationary mean.
"""
from static_active_hodge_projection import make_grad,fit
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,drift
from pathlib import Path
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def prepare(M):
 rad=np.sqrt(M.K)/M.kap;bands=[(rad>=lo)&(rad<hi) for lo,hi in [(0,3),(3,6),(6,9.000001)]]
 counts=[]
 for mask in bands:
  c=np.zeros(M.N)
  for p in M.keys[mask]:
   for q in M.keys:
    i=M.idx.get(tuple(p-q))
    if i is not None:c[i]+=1
  counts.append(c)
 return bands,counts
def lap(M,X,pre):
 bands,counts=pre;N=M.N;x0=X[:,M.i0].real;sq=abs(X)**2
 v=[np.zeros(len(X))];ener=[]
 for mask,c in zip(bands,counts):
  n=int(mask.sum());z=int(mask[M.i0]);E=.5*np.sum(sq[:,mask],axis=1);ener.append(E)
  v.extend([np.full(len(X),n),(2*N*z+4*n)*x0,4*np.sum(M.K[mask])*x0,
      4*(sq@c)+2*N*z*np.sum(sq,axis=1),(n+2*z)*x0])
 v.append(3*N*np.sum(sq,axis=1))
 for i,mi in enumerate(bands):
  for j,mj in enumerate(bands[i:],i):
   v.append(mi.sum()*ener[j]+mj.sum()*ener[i]+(4*ener[i] if i==j else 0))
 v.extend([np.zeros(len(X)),np.zeros(len(X))])
 return np.stack(v,axis=1)
def grad(M,X):
 Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3)
 return make_grad(M,X,Y,sq,cube)
def check():
 R=3;r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pre=prepare(M);ii=np.arange(M.N)-M.i0
 X=(.02*np.cos(ii)+.01j*np.sin(ii))[None];exact=lap(M,X,pre)[0];res=np.zeros_like(exact)
 E=[np.eye(M.N,dtype=complex)[M.i0]]
 for k in range(M.i0+1,M.N):
  l=M.N-1-k
  a=np.zeros(M.N,complex);a[k]=a[l]=1/np.sqrt(2);E.append(a)
  a=np.zeros(M.N,complex);a[k]=1j/np.sqrt(2);a[l]=-1j/np.sqrt(2);E.append(a)
 eps=1e-5
 for e in E:
  Gp,_=grad(M,X+eps*e[None]);Gm,_=grad(M,X-eps*e[None]);res+=((Gp-Gm)[0]@e.conj()).real/(2*eps)
 err=float(np.max(abs(exact-res)));rel=float(np.max(abs(exact-res)/(1+abs(exact))))
 assert rel<2e-7,(err,rel)
 print("lap FD",err,rel,flush=True)
 return err,rel
def run(R,checkres):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pre=prepare(M);allrows=[]
 for seed in SEEDS[R]:
  p=HERE/f"R{R}_static_drift_{seed}_snapshots.npz";rec=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text());assert sha(p)==rec["sha256"]
  data=np.load(p)["snapshots"];levs=[]
  for level in range(2):
   chains=[]
   for ci in range(N):
    Gsum=ysum=lsum=None;esum=jsum=0.
    for i in range(0,data.shape[1],8):
     X=data[level,i:i+8,ci,:];Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3);G,labs=make_grad(M,X,Y,sq,cube)
     B=drift(M,X);w=-M.g*M.K*sq
     flat=G.transpose(0,2,1).reshape(-1,len(labs));wf=w.reshape(-1)
     Gm=(flat.conj().T@flat).real;ym=(flat.conj().T@wf).real
     lf=np.einsum('ban,bn->ba',G.conj(),B).real+lap(M,X,pre)
     j=(np.sum((B.conj()*w).real,axis=1)-2*M.g*np.sum(M.K)*X[:,M.i0].real)
     if Gsum is None:Gsum=Gm;ysum=ym;lsum=lf.sum(0)
     else:Gsum+=Gm;ysum+=ym;lsum+=lf.sum(0)
     esum+=np.vdot(wf,wf).real;jsum+=j.sum()
    n=data.shape[1];chains.append(dict(G=Gsum/n,y=ysum/n,lf=lsum/n,e=esum/n,j=jsum/n))
   levs.append(chains)
  allrows.append(levs)
 def calc(skip=None):
  result=[]
  for l in range(2):
   data=[[v for c,v in enumerate(allrows[rr][l]) if skip!=(rr,c)] for rr in range(2)]
   vals=[]
   for rr in range(2):
    train=data[1-rr];test=data[rr];theta,rank=fit(np.mean([x["G"]for x in train],0),np.mean([x["y"]for x in train],0))
    es=[] 
    for x in test:
     res=x["e"]-2*theta@x["y"]+theta@x["G"]@theta
     jc=x["j"]-theta@x["lf"]
     es.append([rank,x["j"],jc,res,res-jc])
    vals.append(np.mean(es,0))
   result.append(vals)
  return np.array(result)
 point=calc();jk=np.array([calc((r,c))for r in range(2)for c in range(N)])
 # overall two independent roots average, leave-one-chain re-fit opposite root
 pm=point.mean(1);jm=jk.mean(2)
 se=np.sqrt((len(jm)-1)/len(jm)*((jm-jm.mean(0))**2).sum(0))
 data=dict(scope="same static snapshots only, cross-fit gradient stationary-control identity; finite estimates not true invariant certificate",R=R,labels=labs,
 columns=["fit_gradient_rank","raw_true_energy_plugin","control_true_energy_plugin","projection_residual_energy","missing_gradient_energy_plugin"],per_held_root=point.tolist(),mean=pm.tolist(),chain_crossfit_jackknife_SE=se.tolist(),lap_FD=checkres)
 (HERE/f"R{R}_static_hodge_energy_control_variate.json").write_text(json.dumps(data,indent=2)+"\n")
 print(R,"fine mean",pm[1].tolist(),"SE",se[1].tolist(),"roots",point[1].tolist(),flush=True)
if __name__=="__main__":
 e=check()
 for R in PARAM:run(R,e)

