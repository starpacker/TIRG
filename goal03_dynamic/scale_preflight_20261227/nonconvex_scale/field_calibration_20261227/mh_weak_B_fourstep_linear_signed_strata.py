"""Exact algebraic stratification of linear propagation by common MH gate,
with full physical cubic orbit before norms. QMC mathematical display only."""
from mh_weak_B_fourstep_linear_remainder_stein import *
def edec1(x,eta):
 m,y,al,_,ell,g,_=edge(x,eta);a0,b0=u(x);ma,mb=u(m)
 w=al[:,None,None]*(ell<0)[:,None,None]*2*h;be=(1-al[:,None,None])
 return np.stack((ma-da*a0,be*(a0-ma),w*((m[:,q]+eta[:,q]/2)*g[:,p]+(m[:,p]+eta[:,p]/2)*g[:,q])),axis=1),np.stack((mb-db*b0,be*(b0-mb),w*g[:,r]),axis=1)
def edec(x,eta):
 a=edec1(x,eta);b=edec1(x,-eta);return tuple(.5*(u+v)for u,v in zip(a,b))
def mixstr(z,eta,fun,delta=False):
 _,y,al,*_=edge(z,eta);f0=fun(z);f1=fun(y)
 w=al.reshape((-1,)+(1,)*(f0[0].ndim-1))
 if delta:return tuple(w*(b-a)for a,b in zip(f0,f1))
 return tuple(a+w*(b-a)for a,b in zip(f0,f1))
def pe(x,eta0,eta1,eta2):
 e=edec(x,eta0)
 l=mixstr(x,eta1,lambda z:edec(z,eta0),True)
 l2=mixstr(x,eta2,lambda z:mixstr(z,eta1,lambda w:edec(w,eta0),True),True)
 # axes batch, propagation order, e_stratum, orientation, camera leg.
 k0=1+da+db+da*da+da*db+db*db;k1=2+da+db
 return tuple(np.stack((k0*a,k1*b,c),axis=1)for a,b,c in zip(e,l,l2))
def jd1(x,eta):
 G,f,U,_=model(x);m=x-h*G;y=m+eta;Gy,fy,Uy,_=model(y)
 ell=U-Uy-np.sum(abs(x-y+h*Gy)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h)
 al=np.exp(np.minimum(0.,ell));z=y-x-h*Gy
 grad=.5*(G-Gy+Q[None]*z+proj(field(y)**2*field(z))/2)
 # keep derivative, common bulk drift scalar, and common log-gate gradient separate
 bd=-.5*h*al*np.sum((fy.conj()*(G+Gy)).real,axis=1)
 bg=h*al*(ell<0)*np.sum(((f+fy).conj()*grad).real,axis=1)
 aa,bb=u(y);fa=f+fy
 return np.stack((h*al[:,None,None]*(fa[:,p]*y[:,q]+fa[:,q]*y[:,p]),bd[:,None,None]*aa,bg[:,None,None]*aa),axis=1),np.stack((h*al[:,None,None]*fa[:,r],bd[:,None,None]*bb,bg[:,None,None]*bb),axis=1)
def jd(x,eta):
 a=jd1(x,eta);b=jd1(x,-eta);return tuple(.5*(u+v)for u,v in zip(a,b))
def run(root,lg):
 Z=ndtri(qmc.Sobol(5*N,scramble=True,seed=root).random_base2(lg));sw=0.;sums=np.zeros((3,3,3));s2=np.zeros_like(sums);totals=np.zeros(7);total2=np.zeros(7)
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:N])*np.sqrt(v)[None];eta=[np.sqrt(2*h)*realvec(zz[:,j*N:(j+1)*N])for j in range(1,5)]
  _,_,_,quart=model(x);w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  A,B=pe(x,*eta[1:]);C,D=jd(x,eta[0])
  # signed projected sum across orientations and camera legs, no separate charge per leg.
  val=(A[:,:,:,None].conj()*D[:,None,None]-C[:,None,None].conj()*B[:,:,:,None]).real
  val=(val*cw[None,None,None,None,None,:]).mean(axis=-2).sum(axis=-1)
  sums+=np.einsum('n,nijk->ijk',w,val);s2+=np.einsum('n,nijk->ijk',w,val*val)
  main=val[:,0].sum(axis=(1,2));prop=val[:,1:].sum(axis=(1,2,3));d=val[:,:,0].sum(axis=(1,2));beta=val[:,:,1].sum(axis=(1,2));gate=val[:,:,2].sum(axis=(1,2))
  # bias after aggregating all true parts 
  a1=np.column_stack((main,prop,d,beta,gate,main+prop,val[:,0,0].sum(axis=1)))
  totals+=w@a1;total2+=w@(a1*a1)
 return dict(root=root,n=len(Z),axes=['propagation: identity,L,L²','e: deterministic,beta_mean,gate_gradient','J: derivative,common_drift,gate_gradient'],mean=(sums/sw).tolist(),rms=np.sqrt(s2/sw).tolist(),aggregate_columns=['main','propagation_correction','e_deterministic','e_beta','e_gradient','total','main_e_deterministic'],aggregate_mean=(totals/sw).tolist(),aggregate_rms=np.sqrt(total2/sw).tolist())
if __name__=='__main__':
 rows=[]
 for root in (8751,8752):
  z=run(root,8);rows.append(z);print(z,flush=True)
  (HERE/'MH_WEAK_B_FOURSTEP_LINEAR_SIGNED_STRATA.json').write_text(json.dumps(dict(scope='actual conditional exact algebra, common gate and full-orbit signed decomposition; mathematical QMC only, no strict norms',runs=rows),indent=2)+'\n')
