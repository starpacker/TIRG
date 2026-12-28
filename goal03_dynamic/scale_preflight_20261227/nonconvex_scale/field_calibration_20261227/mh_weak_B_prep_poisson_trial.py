"""Gaussian Poisson trial for actual nonstationary preparation F.
All inputs mathematical static Gaussian, no physical trajectory."""
from mh_weak_B_prep_full_orbit import *
from mh_weak_B_prep_krylov import sample_forR
from mh_weak_B_charged_stein import gate
def build(tr):
 F=polynomial_F(tr,True);psi={t:c/(1-np.prod(D0[list(t)]))for t,c in F.items()}
 deg={}
 for j in (1,3,5):
  p={t:c for t,c in F.items()if len(t)==j};q={t:c for t,c in psi.items()if len(t)==j}
  dp=sum(c*c*norm(t)*(1-np.prod(D0[list(t)]))for t,c in q.items())
  deg[j]=dict(F_L2=gnorm(p),psi_L2=gnorm(q),psi_dirichlet=dp)
 print('basis',deg,'F',gnorm(F),'psi',gnorm(psi),flush=True)
 return F,psi,deg
def run(F,psi,root,lg=9):
 fp=prepare_poly(F);pp=prepare_poly(psi);kp=prepare_poly(psi,1)
 # average reference terminal propagation for n=48,52,56,60
 pster={t:c*sum(1-np.prod(D0[list(t)])**n for n in (48,52,56,60))/4 for t,c in psi.items()}
 sp=prepare_poly(pster)
 Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));sw=0.;mom=[];res=[];ss=[]
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);z=x/np.sqrt(v)[None]
  F0=eval_poly(z,fp);ps=eval_poly(z,pp);kg=eval_poly(z,kp);ss0=eval_poly(z,sp)
  assert np.max(abs(F0-ps+kg))<2e-10
  pairs=[]
  for k in (1,2):
   eta=realvec(zz[:,123*k:123*(k+1)]);p=[]
   for sig in (1,-1):
    y=m+sig*math.sqrt(2*h)*eta;yg=D0[None]*x+sig*np.sqrt(sig2)[None]*eta
    cc=cond(x,G,f,U,y);alpha=cc[1];py=eval_poly(y/np.sqrt(v)[None],pp);pgy=eval_poly(yg/np.sqrt(v)[None],pp);sv=eval_poly(y/np.sqrt(v)[None],sp)
    tf=.5*np.sum((f.conj()*(y-x+h*G)).real,axis=1)
    p.append(np.column_stack((alpha*(py-ps)-(pgy-ps),.5*alpha*(py-ps)**2,alpha*tf*(sv-ss0),.5*alpha*(sv-ss0)**2)))
   pairs.append((p[0]+p[1])/2)
  q1,q2=pairs
  mom.append(w[:,None]*np.column_stack((F0,ps,ss0,F0**2,ps**2,ss0**2)))
  res.append(w[:,None]*np.column_stack((q1[:,0],q2[:,0],q1[:,0]*q2[:,0],(q1[:,0]**2+q2[:,0]**2)/2,
                         (q1[:,1]+q2[:,1])/2,(q1[:,2]+q2[:,2])/2,(q1[:,3]+q2[:,3])/2)))
  sw+=w.sum()
 rr=np.concatenate(res).sum(0)/sw;mm=np.concatenate(mom).sum(0)/sw
 row=dict(root=root,n=len(Z),F_L2=math.sqrt(mm[3]),psi_L2=math.sqrt(mm[4]),terminal_reference_diff_L2=math.sqrt(mm[5]),poisson_residual_cross_square=rr[2],poisson_residual_jensen_L2=math.sqrt(rr[3]),poisson_residual_cross_L2=math.sqrt(max(0,rr[2])),actual_psi_Dirichlet=rr[4],signed_source_terminal_reference=rr[5],actual_terminal_reference_Dirichlet=rr[6])
 print(row,flush=True);return row
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');F,psi,meta=build(tr)
 rows=[run(F,psi,r,9)for r in (65101,65102)]
 (HERE/'MH_WEAK_B_PREP_POISSON_TRIAL.json').write_text(json.dumps(dict(scope='actual K Poisson residual diagnostic, Gaussian reference inverse only, no claim true propagation',basis=meta,rows=rows),indent=2)+'\n')
