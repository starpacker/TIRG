"""Corrected actual camera low coordinates: centered drift and cross diffusion audits.
Only the already authorized static samples; Markov projection is reference only.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,drift
from pathlib import Path
import numpy as np,json,hashlib
from scipy.optimize import nnls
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

from static_drift_moment_diagnostic import NOISE
def real(a):return np.stack([np.sqrt(2)*a.real,np.sqrt(2)*a.imag],axis=-1).reshape(len(a),-1)
def batch(M,X,pr):
 b=drift(M,X);eta=[];Le=[];G=[]
 for p in pr:
    e,l,c=evaluate(M,X,b,p);eta.append(e);Le.append(l)
    c[:,p['ip']]+=1;gg=real_grad(M,c);G.extend([np.sqrt(2)*gg.real,np.sqrt(2)*gg.imag])
 ids=[p['ip']for p in pr];a=real(np.stack(eta,1));x=real(X[:,ids]);ly=real(b[:,ids]+np.stack(Le,1))
 J=np.stack(G,1);gram=J@np.swapaxes(J,1,2)
 return x,a,ly,gram
def main(R):
 r,h0=PARAM[R];M=FieldStrang(R,r,h0,H).model
 low=np.max(abs(M.keys),axis=1)*3/M.kap<np.sqrt(18.);low|=np.isin(M.K,[9,18,45])
 pr=[prep(M,low,p)for p in PS];roots=[]
 for seed in SEEDS[R]:
    p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rc=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rc['sha256']
    snap=np.load(p)['snapshots'];levels=[]
    for lev in range(2):
      chains=[]
      for ci in range(N):
       X=snap[lev,::15,ci,:];out=[batch(M,X[j:j+3],pr)for j in range(0,len(X),3)]
       chains.append([np.concatenate([o[k]for o in out])for k in range(4)])
      levels.append(chains)
    roots.append(levels)
 report={}
 for cam,ps in CAM.items():
    inds=np.array([2*PS.index(p)+q for p in ps for q in (0,1)])
    sig=np.array([NOISE[int(9*np.dot(p,p))]for p in ps for _ in (0,1)])
    vals=[]
    for lev in range(2):
       folds=[]
       for train in range(2):
        x,a,b,G=map(np.concatenate,zip(*roots[train][lev]))
        y=x+a;y=y[:,inds];b=b[:,inds]
        rate=np.maximum(.1,-(y*b).reshape(len(y),3,2).sum((0,2))/(y*y).reshape(len(y),3,2).sum((0,2)))
        rates=np.repeat(rate,2)
        # Separable convex quartic potential fit by nonnegative least squares;
        # rate>=.1 is the actual global contraction (not local linearization).
        pars=[]
        for k in range(3):
          yy=y[:,2*k:2*k+2];bb=b[:,2*k:2*k+2]
          mat=np.column_stack([yy.ravel(),(yy*np.sum(yy*yy,axis=1)[:,None]).ravel()])
          c=nnls(mat,(-bb-.1*yy).ravel())[0];pars.append([c[0]+.1,c[1]])
        pars=np.array(pars)
        D=[]
        for xt,at,bt,Gt in roots[1-train][lev]:
          x=xt[:,inds];a=at[:,inds];y=x+a;bb=bt[:,inds]
          G=Gt[:,inds][:,:,inds];l,U=np.linalg.eigh(G);assert l.min()>0
          sqrtG=(U*np.sqrt(l)[:,None,:])@U.transpose(0,2,1)
          residual=bb+y*rates
          rs=np.mean(residual**2,axis=0)
          yr=y.reshape(len(y),3,2);br=bb.reshape(len(y),3,2)
          rn=br+yr*(pars[:,0][None,:,None]+pars[:,1][None,:,None]*np.sum(yr**2,axis=2)[:,:,None])
          rsn=np.mean(np.sum(rn**2,axis=2),axis=0)
          cs=np.mean(a*a,axis=0)
          ds=np.mean(np.sum((sqrtG-np.eye(6))**2,axis=2),axis=0)
          rad=np.sqrt(cs)+np.sqrt(rs)/rates+np.sqrt(ds/rates)
          W=5*np.sum(rad**2/sig)/2;I=4*W
          D.append(dict(nonlinear_residual2_pair=rsn.tolist(),residual2=rs.tolist(),readout_correction2=cs.tolist(),diffusion_sqrt_error2=ds.tolist(),W_five_frame=float(W),I_five_frame_glued_upper_plugin=float(I),drift_only=float(10*np.sum(rs/rates**2/sig)),noise_only=float(10*np.sum(ds/rates/sig)),readout_only=float(10*np.sum(cs/sig))))
        folds.append(dict(rates=rate.tolist(),convex_quartic=pars.tolist(),held_chains=D))
       # Combine crossfit moment data for each frozen fold; Jensen concavity of
       # sqrt terms implies evaluation from per-fold aggregate raw moments is
       # proper nominal plug-in, not mean of per-chain nonlinear cost.
       v=[]
       for fold in folds:
        c=np.array([r['readout_correction2']for r in fold['held_chains']]).mean(0)
        d=np.array([r['residual2']for r in fold['held_chains']]).mean(0)
        e=np.array([r['diffusion_sqrt_error2']for r in fold['held_chains']]).mean(0)
        rates=np.repeat(fold['rates'],2)
        rn=np.array([r['nonlinear_residual2_pair']for r in fold['held_chains']]).mean(0)
        lam=np.array(fold['convex_quartic'])[:,0];dn=e.reshape(3,2).sum(1)
        sn=(np.sqrt(rn)+np.sqrt(rn+4*lam*dn))/(2*lam)
        cpair=c.reshape(3,2).sum(1)
        nonlin=float(10*np.sum((np.sqrt(cpair)+sn)**2/sig[::2]))
        v.append([float(10*np.sum((np.sqrt(c)+np.sqrt(d)/rates+np.sqrt(e/rates))**2/sig)),float(10*np.sum(c/sig)),float(10*np.sum(d/rates**2/sig)),float(10*np.sum(e/rates/sig)),nonlin])
       vals.append(dict(folds=folds,fold_moment_bounds_nominal=v))
    report[cam]=vals
 out=dict(R=R,scope='old static unordered stride15 only; original camera unchanged; corrected variable OU coupling sufficient criterion nominal plug-in, not strict direction bound',cameras=report)
 (HERE/f'R{R}_static_corrected_camera_ou_coupling.json').write_text(json.dumps(out,indent=2)+'\n')
 for cam in CAM:print(R,cam,'fine rates',[r['rates']for r in report[cam][1]['folds']],'glued total/readout/drift/diffusion',report[cam][1]['fold_moment_bounds_nominal'],flush=True)
if __name__=='__main__':
 for R in PARAM:main(R)
