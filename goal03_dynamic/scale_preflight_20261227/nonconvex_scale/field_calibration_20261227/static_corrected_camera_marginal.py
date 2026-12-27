"""Corrected actual camera low coordinates: centered drift and cross diffusion audits.
Only the already authorized static samples; Markov projection is reference only.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,drift
from static_low_centered_stein import low_features,fit_modes,predict
from pathlib import Path
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
PS=[(1,0,0),(-1,-1,0),(1,2,0),(2,1,0)]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def prep(M,low,p):
 k=M.keys;K=M.K;p=np.array(p);ip=M.idx[tuple(p)];C=1/(K+M.m[0]);lam=M.kap
 part=p-k;j=np.array([M.idx.get(tuple(v),-1)for v in part]);i=np.flatnonzero(j>=0);j=j[i]
 ok=~(low[i]&low[j]);i=i[ok];j=j[ok];W=-9*M.g*np.sum(k[i]*k[j],axis=1)/(lam+K[i]+K[j]+2*M.m[0])
 ij=k[:,None,:]+k[None,:,:];R=M.R;tab=np.full((2*R+1,)*3,-1,int);tab[tuple((k+R).T)]=np.arange(M.N)
 kk=p-ij;ok=np.all(abs(kk)<=R,axis=2);km=np.full(ok.shape,-1);km[ok]=tab[tuple((kk[ok]+R).T)]
 I,J=np.nonzero(km>=0);Kk=km[I,J];ok=~(low[I]&low[J]&low[Kk]);I=I[ok];J=J[ok];Kk=Kk[ok]
 T=(-M.u/6)/(lam+K[I]+K[J]+K[Kk]+3*M.m[0]);mc=~low
 ctr=(-M.u/6)*mc/(lam+2*K+K[ip]+3*M.m[0]);lin=-3*np.dot(C,ctr);lap=6*ctr.sum()
 starts=np.r_[0,np.flatnonzero(np.diff(I))+1];unique=I[starts]
 return dict(i=i,j=j,I=I,J=J,K=Kk,W=W,T=T,ip=ip,lin=lin,lap=lap,starts=starts,unique=unique)
def evaluate(M,X,b,p):
 i,j,I,J,K,W,T,ip=[p[z]for z in ('i','j','I','J','K','W','T','ip')]
 eta=(X[:,i]*X[:,j])@W+(X[:,I]*X[:,J]*X[:,K])@T+p['lin']*X[:,ip]
 Le=2*(b[:,i]*X[:,j])@W+3*(b[:,I]*X[:,J]*X[:,K])@T+p['lin']*b[:,ip]+p['lap']*X[:,ip]
 c=np.zeros_like(X);c[:,i]=2*W[None]*X[:,j];q=3*T[None]*X[:,J]*X[:,K];c[:,p['unique']]+=np.add.reduceat(q,p['starts'],axis=1);c[:,ip]+=p['lin']
 return eta,Le,c
def real_grad(M,c):
 # columns correspond to zero Fourier real coordinate, then paired cosine/sine.
 ix=np.arange(M.i0+1,M.N);im=M.N-1-ix
 a=(c[:,ix]+c[:,im])/np.sqrt(2);b=1j*(c[:,ix]-c[:,im])/np.sqrt(2)
 out=np.empty((len(c),M.N),complex);out[:,0]=c[:,M.i0];out[:,1::2]=a;out[:,2::2]=b
 return out
def batch(M,X,low,pr):
 b=drift(M,X);Y=X.copy();LY=b.copy();deta=[];gall=[];gh=[];etas=[]
 ix=np.arange(M.i0+1,M.N);hm=np.r_[not low[M.i0],np.repeat(~low[ix],2)]
 for q in pr:
  i=q['ip'];eta,Le,c=evaluate(M,X,b,q)
  Y[:,i]+=eta;Y[:,M.N-1-i]=Y[:,i].conj();LY[:,i]+=Le;LY[:,M.N-1-i]=LY[:,i].conj()
  etas.append(eta);deta.append(np.stack([np.sum(abs(c)**2,1),np.sum(abs(c[:,~low])**2,1)],1))
  c[:,i]+=1;gr=real_grad(M,c);gall.extend([np.sqrt(2)*gr.real,np.sqrt(2)*gr.imag])
 ids=np.array([q['ip']for q in pr]);lid=np.array([np.where(np.flatnonzero(low)==i)[0][0]for i in ids])
 G=np.stack(gall,1);Dmat=np.einsum('sin,sjn->sij',G,G);cross=G[:,:,hm]
 diag=np.stack([np.sum((Dmat-np.eye(len(gall))[None])**2,axis=(1,2)),np.sum(cross*cross,axis=(1,2)),np.linalg.eigvalsh(Dmat).min(1),np.linalg.eigvalsh(Dmat).max(1)],1)
 return dict(rawf=low_features(M,X,low)[:,lid],corf=low_features(M,Y,low)[:,lid],rawb=b[:,ids],corb=LY[:,ids],eta=np.stack(etas,1),der=np.stack(deta,1),diag=diag)
def concat(xs):return {k:np.concatenate([v[k]for v in xs])for k in xs[0]}
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model
 low=np.max(abs(M.keys),axis=1)*3/M.kap<np.sqrt(18.)
 # Add all cubic symmetry orbits of the finitely many camera shells.
 low |= np.isin(M.K,[9,18,45])
 pr=[prep(M,low,p)for p in PS];roots=[];shas=[]
 for seed in SEEDS[R]:
  src=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(src)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(src)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    X=arr[l,::8,c,:];chains.append(concat([batch(M,X[j:j+3],low,pr)for j in range(0,len(X),3)]))
   levels.append(chains)
  roots.append(levels)
 def calc(skip=None):
  out=[];dg=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)];vals=[];dgs=[]
   for rr in range(2):
    tr=concat(data[1-rr]);te=concat(data[rr]);cols=[]
    for variant in ('raw','cor'):
     c=fit_modes(tr[variant+'f'],tr[variant+'b']);pred=predict(te[variant+'f'],c);y=te[variant+'b'];e=y-pred
     cols.append(np.stack([np.mean(abs(y)**2,0),np.mean(abs(e)**2,0),np.mean(abs(pred)**2,0)],1))
    vals.append(np.concatenate([*cols,np.mean(abs(te['eta'])**2,0)[:,None],te['der'].mean(0)],1));dgs.append(te['diag'].mean(0))
   out.append(vals);dg.append(dgs)
  return np.array(out),np.array(dg)
 a,bm=calc();jk=[calc((r,c))for r in range(2)for c in range(N)];j=np.array([z[0]for z in jk]);k=np.array([z[1]for z in jk]);avg=a.mean(1);dm=bm.mean(1);jm=j.mean(2);km=k.mean(2)
 se=np.sqrt((len(j)-1)/len(j)*((jm-jm.mean(0))**2).sum(0));de=np.sqrt((len(k)-1)/len(k)*((km-km.mean(0))**2).sum(0))
 out=dict(scope='corrected camera low state, actual marginal projection diagnostics, fixed already authorized static subset; no true conditional certification',R=R,kappa=M.kap,raw_sha256=shas,nlow=int(low.sum()),snapshot_stride=8,camera_modes=PS,columns=['raw_b_norm2','raw_centered','raw_pred_norm2','corrected_b_norm2','corrected_centered','corrected_pred_norm2','eta_norm2','eta_gradient_norm2','eta_high_gradient_norm2'],axes=['level','held_root','mode','column'],root_points=a.tolist(),root_mean=avg.tolist(),chain_refit_jackknife_SE=se.tolist(),diffusion_columns=['matrix_deviation_frobenius_squared','high_cross_block_frobenius_squared','min_diffusion_eig','max_diffusion_eig'],diffusion_root_points=bm.tolist(),diffusion_mean=dm.tolist(),diffusion_chain_SE=de.tolist())
 (HERE/f'R{R}_static_corrected_camera_marginal.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine raw/corrected centered',avg[1][:,[1,4]].tolist(),'diff',dm[1].tolist(),flush=True)
def check():
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;low=np.max(abs(M.keys),axis=1)*3/M.kap<np.sqrt(18.);low|=np.isin(M.K,[9,18,45]);k=np.arange(M.N)-M.i0;X=(.03*np.cos(k)+.02j*np.sin(k))[None];b0=-(M.K+M.m[0])*X
 q=prep(M,low,PS[2]);e,L,c=evaluate(M,X,b0,q)
 # Real-coordinate gradient directional audit against polynomial finite differences.
 beta=drift(M,X);t=1e-5/max(1,np.linalg.norm(beta));ep=evaluate(M,X+t*beta,b0,q)[0];em=evaluate(M,X-t*beta,b0,q)[0];err=abs(np.sum(c*beta,axis=1)-(ep-em)/(2*t)).max();assert err<1e-8
 print('generic high correction gradient audit',err,flush=True)
if __name__=='__main__':
 check()
 for R in PARAM:run(R)
