"""Full-orbit true linear propagation remainder after fixed two-sided dual trials.
Static Gaussian mathematical quadrature, no physical trajectories or refit.
Core identity P(K)=K²+(da+db)K+da²+da db+db².
"""
from mh_weak_B_fourstep_signed_quadratic import *
from scipy.linalg import solve
def trials(tr):
 out=[]
 for l,S in enumerate(sectors):
  E,DE,O,DO,J=[tr[f'{l}_1_{k}']for k in ('M1','D1','M2','D2','J')]
  Ke=np.eye(len(E))-solve(E,DE,assume_a='pos');Ko=np.eye(len(O))-solve(O,DO,assume_a='pos')
  AA=np.zeros_like(tr[f'{l}_1_AA']);BB=np.zeros_like(tr[f'{l}_1_OO'])
  aa,bb=da[0,l],db[0,l]
  AA[:,S['ia']]=[aa**j for j in range(5)];BB[:,0]=[bb**j for j in range(5)]
  DD=np.zeros((4,len(E)));GG=np.zeros((4,len(O)))
  for i in range(2,-1,-1):
   DD[i]=solve(E,J@BB[2-i],assume_a='pos')+Ke@DD[i+1]
   GG[i]=solve(O,J.T@AA[2-i],assume_a='pos')+Ko@GG[i+1]
  out.append((np.array([aa**i for i in range(3)])@DD[:3]/S['b_scale'],np.array([bb**i for i in range(3)])@GG[:3]/S['a_scale']))
 return out
def eval_trial(x,coeff):
 z=x/np.sqrt(v)[None];n=len(x);gA=np.empty((n,len(rr),3),complex);gB=gA.copy()
 for j,rid in enumerate(rr):
  zz=z[:,rid]
  for l,S in enumerate(sectors):
   e,o=feat_sector(zz,S);A,B=coeff[l];gA[:,j,l]=e@A;gB[:,j,l]=o@B
 return gA,gB
# e_a,e_b need not be independent of each other: only linear products here.
def mix(z,eta,fun):
 _,y,al,*_=edge(z,eta);f0=fun(z);f1=fun(y)
 return tuple((1-al[:,None,None])*a+al[:,None,None]*b for a,b in zip(f0,f1))
def p_e(x,et0,et1,et2):
 e0=anti(x,et0,'stein')
 e1=mix(x,et1,lambda z:anti(z,et0,'stein'))
 e2=mix(x,et2,lambda z:mix(z,et1,lambda w:anti(w,et0,'stein')))
 k0=da*da+da*db+db*db;k1=da+db
 Pe=tuple(k0*a+k1*b+c for a,b,c in zip(e0,e1,e2))
 return e0,Pe
def run(root,lg,coeff):
 Z=ndtri(qmc.Sobol(5*N,scramble=True,seed=root).random_base2(lg));sw=0.;sums=np.zeros((2,5));ss=np.zeros((2,5));rej=0.
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:N])*np.sqrt(v)[None];eta=[np.sqrt(2*h)*realvec(zz[:,j*N:(j+1)*N])for j in range(1,5)]
  _,y,al,score,_,_,quart=edge(x,eta[0]);w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w);rej+=w@(1-al)
  ux=u(x);uy=u(y);ex,px=p_e(x,*eta[1:]);ey,py=p_e(y,*eta[1:])
  JA=(np.conj(px[0])*uy[1]-np.conj(py[0])*ux[1]).real
  JB=(np.conj(ux[0])*py[1]-np.conj(uy[0])*px[1]).real
  JA*=al[:,None,None]*score[:,None,None]/2;JB*=al[:,None,None]*score[:,None,None]/2
  ga,gb=eval_trial(x,coeff);ha,hb=eval_trial(y,coeff)
  # stationary reversible edge: symmetrized x,y values, rejected x.
  qa=(np.conj(ex[0])*ga).real;qb=(np.conj(gb)*ex[1]).real
  ta=(np.conj(ey[0])*ha).real;tb=(np.conj(hb)*ey[1]).real
  QA=qa+.5*al[:,None,None]*(ta-qa);QB=qb+.5*al[:,None,None]*(tb-qb)
  X=np.stack((JA,JB,QA,QB,JA+JB-QA-QB),axis=1)*cw[None,None,None,:]
  for k,val in enumerate((X.mean(2).sum(-1),X[:,:,0,:].sum(-1))):
   sums[k]+=w@val;ss[k]+=w@(val*val)
 print(root,flush=True)
 return dict(root=root,n=len(Z),columns=['actual_linear_left','actual_linear_right','fixed_trial_left','fixed_trial_right','signed_dual_remainder'],mean=(sums/sw).tolist(),rms=np.sqrt(ss/sw).tolist(),reject_display=float(rej/sw),orientation_count=len(rr))
def toy():
 rng=np.random.default_rng(991);A=rng.normal(size=(6,6));K0=(A+A.T)/20;J=rng.normal(size=(6,6));J=(J-J.T)/20;a=rng.normal(size=6);b=rng.normal(size=6);dA=.89;dB=.95
 e=K0@a-dA*a;f=K0@b-dB*b
 P=np.linalg.matrix_power(K0,2)+(dA+dB)*K0+(dA*dA+dA*dB+dB*dB)*np.eye(6)
 E=[np.linalg.matrix_power(K0,i)@a-dA**i*a for i in range(4)];F=[np.linalg.matrix_power(K0,i)@b-dB**i*b for i in range(4)]
 true=sum(E[j]@J@(dB**(3-j)*b)+(dA**j*a)@J@F[3-j]for j in range(4))
 test=(P@e)@J@b+a@J@(P@f)
 assert abs(test-true)<1e-12
 return float(abs(test-true))
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');co=trials(tr);rows=[]
 for root in (8751,8752):
  z=run(root,8,co);rows.append(z);print(z,flush=True)
  (HERE/'MH_WEAK_B_FOURSTEP_LINEAR_REMAINDER.json').write_text(json.dumps(dict(scope='signed full-orbit true linear remainder after fixed dual trials, mathematical static paired proposal quadrature only',toy_absolute_error=toy(),runs=rows),indent=2)+'\n')
