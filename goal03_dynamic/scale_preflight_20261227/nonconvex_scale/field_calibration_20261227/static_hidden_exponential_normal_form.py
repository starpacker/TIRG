"""All-orders Cole-Hopf hidden-only coordinate (no camera change).
Deterministic reanalysis of every 15th stored unordered snapshot from each
previously authorized static root/chain/level. No new trajectories.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,CAM,sha
from pathlib import Path
from scipy.fft import fftn,ifftn,next_fast_len
from math import factorial
import numpy as np,json
HERE=Path(__file__).resolve().parent;DEG=10
def real_basis_columns(E,src):
 return np.stack([(E[...,j]+E[...,j+1])/np.sqrt(2) if c==0 else 1j*(E[...,j]-E[...,j+1])/np.sqrt(2)for j in range(0,len(src),2)for c in [0,1]],axis=-1)
def calc(M,X,cam):
 R=int(round(M.kap*3));P=next_fast_len((DEG+4)*R+1);npix=P**3;g=M.g;K=M.K;u=M.u
 keys=M.keys;coord=tuple((keys%P)[:,j] for j in range(3))
 def fields(co):
    f=np.zeros((len(co),P,P,P),complex);f[:,coord[0],coord[1],coord[2]]=co
    return (ifftn(f,axes=(-3,-2,-1))*npix).real
 def modes(f):return (fftn(f,axes=(-3,-2,-1))/npix)[:,coord[0],coord[1],coord[2]]
 Y=fields(X);A=sum(fields(3j*keys[:,j]*X)**2 for j in range(3));Ap=modes(A);Aoff=A-fields(Ap)
 Rm=-float(M.rs[0])*X-u*modes(Y**3)/6;Rm[:,M.i0]+=float(M.hs[0]);F=-K*X+Rm+g*Ap
 V=g*Y;E=np.ones_like(V);term=np.ones_like(V);psi=Y.copy()
 for j in range(1,DEG+1):
    term=term*V/j;E+=term;psi+=Y*term/(j+1)
 Eprev=E-term
 psiP=modes(psi)
 L=modes(E*fields(F))+g*M.N*modes(Eprev)
 residual=-g*modes(E*Aoff)
 # Polynomial derivative boundary is included, exact polynomial identity.
 rhs=-K*psiP+modes(E*fields(Rm))+residual+g*modes(term*A)+g*M.N*modes(Eprev)
 error=np.max(np.abs(L-rhs),axis=1)
 # Actual analytic exponential Taylor error using l1 norm, not grid max.
 S0=abs(g)*np.sum(abs(X),axis=1)
 # At an extremum first derivative vanishes. Coordinate Bernstein twice
 # bounds each mixed second derivative by R²||phi||inf. Nearest grid point
 # then gives sup <= gridmax/[1-(3 pi R/P)²/2].
 eta=(3*3.141592653589794*R/P)**2/2;assert eta<1
 S=np.minimum(S0,abs(g)*np.max(abs(Y),axis=(1,2,3))/(1-eta))
 epsE=np.exp(S)*S**(DEG+1)/factorial(DEG+1)
 UVerr=abs(g)*epsE*np.sqrt(np.mean(Aoff*Aoff,axis=(1,2,3)))
 # Leading order-g² boundary, only high wavenumbers adjacent to cutoff enter low k.
 lead=-g*g*modes(Y*Aoff)
 zerolead=np.max(abs(lead[:,M.i0]))
 out={};EF=fftn(E,axes=(-3,-2,-1))/npix
 for name,ps in cam.items():
    ids=[M.idx[p]for p in ps];vis=set(list(ps)+[tuple(-a for a in p)for p in ps]);hi=np.array([tuple(k)not in vis for k in keys])
    src=np.array([p for k in ps for p in (k,tuple(-a for a in k))])
    dif=(keys[:,None,:]-src[None,:,:])%P
    col=EF[...,dif[:,:,0],dif[:,:,1],dif[:,:,2]];J=real_basis_columns(col,src)
    cross=np.sum(abs(J[:,hi,:])**2,axis=(1,2))
    dif0=keys[:,None,:]-src[None,:,:];ids0=np.array([[M.idx.get(tuple(z),-1)for z in row]for row in dif0])
    lin=np.zeros_like(col);ok=ids0>=0;lin[:,ok]=g*X[:,ids0[ok]]
    Jlin=real_basis_columns(lin,src);crosslin=np.sum(abs(Jlin[:,hi,:])**2,axis=(1,2))
    rest=np.sum(abs(J[:,hi,:]-Jlin[:,hi,:])**2,axis=(1,2))
    ns=np.array([NOISE[int(9*np.dot(p,p))]for p in ps]);dis=np.sum(abs(psiP[:,ids]-X[:,ids])**2/ns,axis=1) # math readout comparison only
    out[name]=np.stack([np.sum(abs(residual[:,hi])**2,axis=1)/M.kap**4,
     np.sum(abs(g*Ap[:,hi])**2,axis=1)/M.kap**4,np.sum(abs(residual[:,ids])**2,axis=1)/M.kap**4,
     np.sum(abs(lead[:,ids])**2,axis=1)/M.kap**4, cross,crosslin,rest,dis,
     np.sum(abs(residual[:,ids]-lead[:,ids])**2,axis=1)/M.kap**4,
     np.minimum(np.sinh(S)**2,np.exp(2*S)*(np.sqrt(cross)+np.sqrt(6)*epsE)**2),
     .25*np.exp(2*S)*(np.sqrt(np.sum(abs(residual[:,hi])**2,axis=1))+UVerr)**2],axis=1)
 return dict(out=out,error=error,S=S,epsE=epsE,UVerr=UVerr,zerolead=zerolead,
             uniform_res=abs(residual[:,M.i0])/M.kap**2,cond=np.exp(2*S))
def main(R):
 r,h0=PARAM[R];M=FieldStrang(R,r,h0,H).model
 pts=[];maxs={k:0. for k in ['error','S','epsE','UVerr','zerolead','cond']};u0=[]
 for seed in SEEDS[R]:
    p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256']
    data=np.load(p)['snapshots'];levs=[]
    for lev in range(2):
     chains=[]
     for ci in range(N):
      x=data[lev,::15,ci];parts={k:[]for k in CAM}
      for j in range(0,len(x),3):
        o=calc(M,x[j:j+3],CAM)
        for key in maxs:maxs[key]=max(maxs[key],float(np.max(o[key])))
        u0.extend(o['uniform_res'])
        for cam in CAM:parts[cam].append(o['out'][cam])
      chains.append([np.concatenate(parts[cam]).mean(0)for cam in CAM])
     levs.append(chains)
    pts.append(levs)
 x=np.concatenate(pts,axis=1);m=x.mean(1);jk=np.array([np.delete(x,c,axis=1).mean(1)for c in range(x.shape[1])])
 se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
 assert maxs['error']<1e-8 and maxs['zerolead']<1e-8
 out=dict(R=R,scope='deterministic static unordered original receipts stride 15, no new physics/arrow, Taylor exact identity numeric checks plus analytic sup truncation, floating FFT not interval',
 axes=['coarse/fine','A/B','metric'],metrics=['hidden_UV_residual_phys_norm2','hidden_original_active_phys_norm2','low_UV_residual_phys_posnorm2','low_leading_shell_posnorm2','true_diffusion_cross_Frob2','quadratic_cross_Frob2','cross_nonlinear_correction_Frob2','hypothetical_full_transform_camera_KL','low_higher_order_posnorm2','oblique_metric_op2_upper','stopped_UV_removal_KL_rate_engineering_upper'],
 point=m.tolist(),chain_jackknife_SE=se.tolist(),max_audit=maxs,max_uniform_UV_residual=float(max(u0)))
 (HERE/f'R{R}_static_hidden_exponential_normal_form.json').write_text(json.dumps(out,indent=2)+'\n')
 print(R,'fine',m[1].tolist(),'audit',maxs,'uniform',max(u0),flush=True)
if __name__=='__main__':
 for R in PARAM:main(R)
