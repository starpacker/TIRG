"""Cross-fitted observed low-polynomial projection of true high commutator.
Variance error of any low-measurable predictor bounds true conditional variance
from above, at population level only. Existing static archive; no acquisition.
"""
from static_wick_high_corrector import prep,evaluate,sha,HERE
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
from static_active_hodge_projection import make_grad
from static_hodge_energy_control_variate import lap,prepare
from static_phase_skew_control_variate import fit
from static_charge_resolvent_residual import fit_resid
import numpy as np,json
def batch(M,X,pr,pre):
 b=drift(M,X);Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3)
 G,_=make_grad(M,X,Y,sq,cube);LF=np.einsum('san,sn->sa',G.conj(),b).real+lap(M,X,pre)
 a,c,la,lc,F2,F3=evaluate(X,b,pr);eta=a+c;Le=la+lc;F=F2+F3
 lam=pr['cfg'][:,2];h=X[:,pr['ip'],None];Lh=b[:,pr['ip'],None];low=Lh-F;comm=Le-lam*eta+F
 K=M.K;cut=18*M.kap**2;ip=pr['ip'];i,j,I,J,Kk=[pr[z]for z in ('i','j','I','J','K')]
 m2=(K[i]<cut)&(K[j]<cut);m3=(K[I]<cut)&(K[J]<cut)&(K[Kk]<cut)
 i=i[m2];j=j[m2];I=I[m3];J=J[m3];Kk=Kk[m3]
 C=1/(K+M.m[0]);f=[h[:,0]]
 pair=X[:,i]*X[:,j];triple=X[:,I]*X[:,J]*X[:,Kk]
 f.extend([pair.sum(1),pair@(-9*np.sum(M.keys[i]*M.keys[j],axis=1)),triple.sum(1)-3*h[:,0]*np.sum(C[K<cut])])
 x0=X[:,M.i0].real
 f.extend([h[:,0]*x0,h[:,0]*x0*x0])
 for lo,hi in [(0,9),(9,18),(18,cut)]:
  mask=(K>=lo)&(K<hi)&(K<cut);E=.5*np.sum(abs(X[:,mask])**2,axis=1);f.append(h[:,0]*E)
 # Also shell-pair and shell-triplet symmetric grouping (generic no target fitting).
 # Each coefficient class retains all valid ordered low monomials.
 pair_classes=np.sort(np.stack([K[i],K[j]],1),axis=1);u2=np.unique(pair_classes,axis=0)
 for key in u2:
  mask=np.all(pair_classes==key[None],1);f.append(pair[:,mask].sum(1))
 trip_classes=np.sort(np.stack([K[I],K[J],K[Kk]],1),axis=1);u3=np.unique(trip_classes,axis=0)
 for key in u3:
  mask=np.all(trip_classes==key[None],1)
  # Wick contraction only when two shell indices equal and p in remaining slot.
  # Raw monomial also legal since low linear term is already in basis.
  f.append(triple[:,mask].sum(1))
 Gam=np.einsum('sn,ni,nj->sij',abs(X)**2,M.keys,M.keys);pen=np.linalg.inv(Gam)[:,0,0]
 return dict(LF=LF,f=np.stack(f,1),h=h,Lh=Lh,F=F[:,2:4],low=low[:,2:4],comm=comm[:,2:4],pen=pen)
def concat(xs):return {k:np.concatenate([v[k]for v in xs])for k in xs[0]}
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pr=prep(M);pre=prepare(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(p)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):chains.append(concat([batch(M,arr[l,j:j+8,c,:],pr,pre)for j in range(0,arr.shape[1],8)]))
   levels.append(chains)
  roots.append(levels)
 lams=pr['cfg'][2:4,2];sigma=np.sqrt(NOISE[9])
 def calc(skip=None):
  out=[]
  for lev in range(2):
   d=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    tr=concat(d[1-rr]);te=concat(d[rr]);rows=[]
    gamma=-np.mean((tr['h'].conj()*tr['low']).real,0)/np.mean(abs(tr['h'])**2,0)
    for z,lam in enumerate(lams):
     def targets(D):
      return np.stack([D['F'][:,z],D['comm'][:,z],D['low'][:,z]+D['comm'][:,z]+gamma[z]*D['h'][:,0]],1)/sigma
     y=targets(tr);v=targets(te);w=1/((lam+te['pen'])*lam)
     res=[]
     for n in (1,9,tr['f'].shape[1]):
      # Unweighted fit ensures an actual low conditional L2 projection candidate.
      c=fit_resid(tr['f'][:,:n],y,np.ones(len(y)))
      def obs(D,y):
       m=D['f'][:,:n]@c;err=y-m;w=1/((lam+D['pen'])*lam)
       return np.stack([abs(y)**2,abs(m)**2,abs(err)**2,2*(m.conj()*err).real,abs(y)**2*w[:,None],abs(err)**2*w[:,None]],axis=-1)
      a=obs(tr,y);b=obs(te,v);co=fit(tr['LF'],a.reshape(len(a),-1));cv=(b.reshape(len(b),-1)-te['LF']@co).reshape(b.shape)
      res.append(np.stack([b.mean(0),cv.mean(0)]))
     rows.append(res)
    vals.append(rows)
   out.append(vals)
  return np.array(out)
 point=calc();jk=np.array([calc((r,c))for r in range(2)for c in range(N)]);avg=point.mean(1);jm=jk.mean(2);se=np.sqrt((len(jk)-1)/len(jk)*((jm-jm.mean(0))**2).sum(0))
 out=dict(scope='actual low polynomial conditional projection diagnostics; independent roots, same static archive, not true conditional law or certificate',R=R,kappa=M.kap,raw_sha256=shas,lambdas_engineering=lams.tolist(),cutoff_physical=18,basis_sizes=[1,9,int(roots[0][0][0]['f'].shape[1])],axes=['level','held_root','lambda','basis','raw/controlled','target','columns'],targets=['high_force','true_commutator','effective_centered_low_plus_comm'],columns=['target_L2','predictor_L2','error_L2','cross','target_weighted_over_lambda','error_weighted_over_lambda'],root_points=point.tolist(),root_mean=avg.tolist(),chain_refit_jackknife_SE=se.tolist())
 (HERE/f'R{R}_static_wick_low_leakage.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine controlled λ1 basis×target residual ratios', (avg[1,0,:,1,:,2]/avg[1,0,:,1,:,0]).tolist(),'basis sizes',out['basis_sizes'],flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
