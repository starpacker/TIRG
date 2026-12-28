"""Signed actual linear residual using conditional OU integration-by-parts J.
Same fixed trials as edge diagnostic. Independent Gaussian math nodes only."""
from mh_weak_B_fourstep_linear_remainder import *
def apr(x,eta):
 G,f,U,_=model(x);m=x-h*G;y=m+eta;Gy,fy,Uy,_=model(y)
 ell=U-Uy-np.sum(abs(x-y+h*Gy)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h)
 al=np.exp(np.minimum(0.,ell));z=y-x-h*Gy
 grad=.5*(G-Gy+Q[None]*z+proj(field(y)**2*field(z))/2)
 b=h*(al*(ell<0)*np.sum(((f+fy).conj()*grad).real,axis=1)-.5*al*np.sum((fy.conj()*(G+Gy)).real,axis=1))
 aa,bb=u(y);fa=f+fy
 A=h*al[:,None,None]*(fa[:,p]*y[:,q]+fa[:,q]*y[:,p])+b[:,None,None]*aa
 B=h*al[:,None,None]*fa[:,r]+b[:,None,None]*bb
 return A,B
def J(x,eta):
 a=apr(x,eta);b=apr(x,-eta);return tuple(.5*(u+v)for u,v in zip(a,b))
def run_stein(root,lg,coeff):
 Z=ndtri(qmc.Sobol(5*N,scramble=True,seed=root).random_base2(lg));sw=0.;sums=np.zeros((2,6));ss=np.zeros((2,6))
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:N])*np.sqrt(v)[None];eta=[np.sqrt(2*h)*realvec(zz[:,j*N:(j+1)*N])for j in range(1,5)]
  _,_,_,quart=model(x);w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  ex,px=p_e(x,*eta[1:])
  JA,JB=J(x,eta[0])
  A=(px[0].conj()*JB).real;B=-(JA.conj()*px[1]).real
  ga,gb=eval_trial(x,coeff)
  QA=(ex[0].conj()*ga).real;QB=(gb.conj()*ex[1]).real
  X=np.stack((A,B,QA,QB,A+B-QA-QB,A+B),axis=1)*cw[None,None,None,:]
  for k,val in enumerate((X.mean(2).sum(-1),X[:,:,0,:].sum(-1))):
   sums[k]+=w@val;ss[k]+=w@(val*val)
 return dict(root=root,n=len(Z),columns=['actual_linear_left','actual_linear_right','fixed_trial_left','fixed_trial_right','signed_dual_remainder','true_linear_total'],mean=(sums/sw).tolist(),rms=np.sqrt(ss/sw).tolist(),orientation_count=len(rr))
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');co=trials(tr);rows=[]
 for root in (8751,8752):
  z=run_stein(root,8,co);rows.append(z);print(z,flush=True)
  (HERE/'MH_WEAK_B_FOURSTEP_LINEAR_REMAINDER_STEIN.json').write_text(json.dumps(dict(scope='signed full-orbit actual linear remainder after fixed dual trials via conditional J OU IBP, mathematical static quadrature only',runs=rows),indent=2)+'\n')
