"""Frozen original MH startup prep: goal-directed residual recursion on average four-pair witness.
Mathematical source/conditional quadrature; not a population certificate.
"""
from mh_weak_B_dual_residual import *
from mh_weak_B_paired_preparation import cp_arr
Sinv=dict(rid=61,triples=triples,counts=counts,starts=starts,nwick=nwick,pairs=np.array([[0,1]]))
def test(trial,x):
 p=np.zeros(len(x))
 for l,S in enumerate(sectors):p+=cw[l]*cp_arr(x,S,trial[f'{l}_1_AA'][4],trial[f'{l}_1_OO'][4])/(S['a_scale']*S['b_scale'])
 return p
def fit(trial,root=197501,lg=11):
 Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(lg));sw=0.;C=np.zeros(len(b0));Cg=C.copy();f2=0.
 for st in range(0,len(Z),64):
  x=realvec(Z[st:st+64])*np.sqrt(v)[None];p=test(trial,x);f0=feat(x)
  Y=field(x);w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-np.mean(Y**4,axis=(1,2,3))/24)
  C+=f0.T@(w*p);Cg+=f0.T@p;f2+=w@(p*p);sw+=sum(w)
 exact=sum(cw[l]*cp_exact(S,trial[f'{l}_1_AA'][4],trial[f'{l}_1_OO'][4])/(S['a_scale']*S['b_scale']) for l,S in enumerate(sectors))
 Cc=C/sw-Cg/len(Z)+exact
 M,D,b=[trial[t]for t in ('h_M','h_D','h_b')];K0=np.eye(len(M))-solve(M,D,assume_a='pos');b0c=solve(M,b,assume_a='pos');Fc=solve(M,Cc,assume_a='pos')
 H=np.zeros((61,len(M)));T=H.copy();wt=np.zeros(60);wt[[47,51,55,59]]=.25
 for j in range(60):H[j+1]=K0@H[j]+b0c
 for j in range(59,-1,-1):T[j]=K0@T[j+1]+wt[j]*Fc
 assert np.max(abs(H[[48,52,56,60]]-trial['hcontrolled_all']))<1e-10
 np.savez_compressed(HERE/'MH_WEAK_B_PREPARATION_DUAL_TRIAL.npz',H=H,T=T,F=Fc,wt=wt,C=Cc,f2=f2/sw)
 return H,T,wt,Fc,f2/sw
def audit(trial,prep,root,lg=9):
 H,T,wt,Fc,f2=prep;Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg))
 sw=0.;statH=np.zeros((2,60,3));statT=np.zeros((60,3));signed=np.zeros((2,60));pnorm=0.;projected=np.zeros(5)
 for st in range(0,len(Z),16):
  zz=Z[st:st+16];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];pairs=[]
  for j in range(2):
   v0=math.sqrt(2*h)*realvec(zz[:,123*(j+1):123*(j+2)])
   pairs.append([cond(x,G,f,U,m+v0),cond(x,G,f,U,m-v0)])
  cp=test(trial,x);F0=feat(x);pnorm+=w@((cp-F0@Fc)**2)
  cs=[eval_cond(z,zm,Sinv,pair) for pair in pairs]
  R=[[],[]];Q=[]
  for c0,pair in zip(cs,pairs):
   # B*1=-J1, no derivative of constant. J direct/Stein as scalar.
   src0=-.5*sum(al*t for yy,al,ind,d,t,r,dJ,b,ch in pair)
   src1=-.5*sum(b for yy,al,ind,d,t,r,dJ,b,ch in pair)
   Kphi=c0[0][1].real
   for j,src in enumerate((src0,src1)):R[j].append(Kphi@H[:60].T-F0@H[1:].T+src[:,None])
   Q.append(Kphi@T[1:].T-F0@T[:60].T+cp[:,None]*wt[None])
  D=F0@T[:60].T
  for j in range(2):
   r1,r2=R[j];statH[j]+=np.einsum('n,nij->ij',w,np.stack((.5*(r1*r1+r2*r2),.5*(r1**4+r2**4),r1*r2),axis=-1))
   signed[j]+=np.sum(w[:,None]*.5*(r1+r2)*D,axis=0)
  q1,q2=Q;statT+=np.einsum('n,nij->ij',w,np.stack((.5*(q1*q1+q2*q2),.5*(q1**4+q2**4),q1*q2),axis=-1))
 return dict(root=root,nodes=len(Z),forward_error=statH/sw,dual_error=statT/sw,signed=signed/sw,F_projection_error_L2=math.sqrt(pnorm/sw),F_trial_norm_L2=math.sqrt(f2))
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');prep=fit(tr);out=[]
 for root in (8751,8752):
  r=audit(tr,prep,root);out.append(r)
  with open(HERE/'MH_WEAK_B_PREPARATION_DUAL.json','w')as f:json.dump(dict(scope='mathematical conditional residual audit; no population certificate',runs=out),f,default=lambda x:x.tolist(),indent=2)
  eh=np.sqrt(r['forward_error'][:,:,0]);eq=np.sqrt(r['dual_error'][:,0]);print(root,'prep signed',np.sum(r['signed'],axis=1),'naive H L2',np.sum(eh,axis=1),'dual product',eh@np.cumsum(eq[::-1])[::-1], 'F projection L2',r['F_projection_error_L2'],flush=True)
