"""Goal-directed actual MH B four-step signed dual residual audit.
Mathematical static pair/conditional Gaussian quadrature; no acquired physical trajectories or strict population sign.
"""
from mh_weak_B_charged_stein import *
from mh_preparation_edge_hodge import make,pairs as gauge_pairs
from fractions import Fraction
cc,rr,mean,_,_,_,_=make(Fraction(7,10))
chimap=defaultdict(float)
for (i,j,k),c0 in zip(gauge_pairs,cc):
 l=122-k
 c=float(c0)*np.sqrt(v[i]*v[j]*v[l])/3
 chimap[key((i,j,l))]+=c
 for p,q,r in ((i,j,l),(i,l,j),(j,l,i)):
  if p+q==122:chimap[(r,)]+=c
chimap[(61,)]+=float(mean)*np.sqrt(v[61])
chi_coeff=np.r_[chimap[(61,)],[sum(chimap[key(t)]/norm(key(t)) for t in groups[ke])*6/len(groups[ke]) for ke in keys]]
# More transparent extraction: invariant Wick feature has each multiset coefficient = multiplicity/n; chi_map is constant per such normalized shell group.
for j,ke in enumerate(keys,1):
 vals=[chimap[t]*len(groups[ke])/n for t,n in Counter(map(key,groups[ke])).items()]
 assert max(vals)-min(vals)<1e-9
 chi_coeff[j]=np.mean(vals)
def chi_phys(x):return feat(x)@chi_coeff
def chi_actual(x,G,f):return chi_phys(x)-h/2*np.sum((f.conj()*G).real,axis=1)
def Xgauss(S):
 V=np.zeros((len(S['em']),len(S['om'])))
 for i,p in enumerate(S['pairs']):
  for j,mp in enumerate(S['o_maps']):
   V[i,j]=sum(co*mul*chimap.get(neg(t),0.)*norm(t)for z,co in mp.items()for t,mul in wickprod(neg(tuple(p)),z).items()if len(t)in (1,3))
 return V
Rg=[S['J0']-((1-S['ed'])[:,None]-(1-S['od'])[None,:])*Xgauss(S)for S in sectors]
def projR(x,y,w,alpha,r,S):
 out=0.
 for rid in rotids:
  E,O=feat_sector(x[:,rid],S);F,P=feat_sector(y[:,rid],S)
  v0=(w*alpha*r/2)[:,None]
  out=out+(E.conj().T@(v0*P)-F.conj().T@(v0*O)).real/len(rotids)
 return out
def sample_forR(zz):
 x=realvec(zz[:,:123])*np.sqrt(v)[None];eta=realvec(zz[:,123:]);G,f,U,quart=model(x);y=x-h*G+math.sqrt(2*h)*eta;H,g,V,_=model(y)
 loga=U-V-np.sum(abs(x-y+h*H)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h)
 alpha=np.exp(np.minimum(0.,loga));tf=.5*np.sum((f.conj()*(y-x+h*G)).real,axis=1);tr=.5*np.sum((g.conj()*(x-y+h*H)).real,axis=1)
 w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24)
 yg=D0[None]*x+np.sqrt(sig2)[None]*eta;_,fg,_,_=model(yg)
 tfg=h*np.sum((f.conj()*(yg-D0[None]*x)).real/sig2[None],axis=1);trg=h*np.sum((fg.conj()*(x-D0[None]*yg)).real/sig2[None],axis=1)
 return x,y,w,alpha,tf-tr+chi_actual(x,G,f)-chi_actual(y,H,g),yg,tfg-trg+chi_phys(x)-chi_phys(yg)
def fit(trial,root=8351,lg=11):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));R=[0.]*3;Gg=[0.]*3;rx2=sw=0.
 for st in range(0,len(Z),32):
  x,y,w,alpha,r,yg,rg=sample_forR(Z[st:st+32]);z=x/np.sqrt(v)[None];zy=y/np.sqrt(v)[None];zg=yg/np.sqrt(v)[None]
  for l,S in enumerate(sectors):
   R[l]+=projR(z,zy,w,alpha,r,S);Gg[l]+=projR(z,zg,np.ones(len(x)),np.ones(len(x)),rg,S)
  sw+=sum(w);rx2+=w@(alpha*r*r)
 data=dict(r2=rx2/sw)
 for l,S in enumerate(sectors):
  vs=[trial[f'{l}_1_{k}']for k in ('M1','D1','M2','D2','J')];E,DE,O,DO,J=vs
  Ke=np.eye(len(E))-solve(E,DE,assume_a='pos');Ko=np.eye(len(O))-solve(O,DO,assume_a='pos')
  Rc=R[l]/sw-Gg[l]/len(Z)+Rg[l]
  AA=trial[f'{l}_1_AA'];BB=trial[f'{l}_1_OO']
  data[f'{l}_R']=Rc
  for name,S0 in [('J',J),('R',Rc)]:
   D=np.zeros((4,len(E)));F=np.zeros((4,len(O)))
   for i in range(2,-1,-1):
    D[i]=solve(E,S0@BB[2-i],assume_a='pos')+Ke@D[i+1]
    F[i]=solve(O,S0.T@AA[2-i],assume_a='pos')+Ko@F[i+1]
   data[f'{l}_{name}_D']=D;data[f'{l}_{name}_F']=F
  data[f'{l}_circ_R']=sum(AA[j]@Rc@BB[3-j] for j in range(4))
  data[f'{l}_circ_J']=sum(AA[j]@J@BB[3-j] for j in range(4))
 np.savez_compressed(HERE/'MH_WEAK_B_DUAL_TRIAL.npz',**data);return data
def derivative(z,d,S):
 p,q=S['pairs'].T;e=d[:,p]*z[:,q]+z[:,p]*d[:,q]
 i,j,k=S['triples'].T
 o=np.add.reduceat(d[:,i]*z[:,j]*z[:,k]+z[:,i]*d[:,j]*z[:,k]+z[:,i]*z[:,j]*d[:,k],S['starts'],axis=1)/S['counts']
 return e,np.column_stack((d[:,S['rid']],o-d[:,S['rid'],None]*S['nwick'][None]))
def cond(x,G,f,U,y):
 H,g,V,_=model(y);log=U-V-np.sum(abs(x-y+h*H)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h)
 al=np.exp(np.minimum(0.,log));u=y-x-h*H
 grad=.5*(G-H+Q[None]*u+proj(field(y)**2*field(u))/2)
 tf=.5*np.sum((f.conj()*(y-x+h*G)).real,axis=1);tr=.5*np.sum((g.conj()*(x-y+h*H)).real,axis=1)
 ch=chi_actual(y,H,g)-chi_actual(x,G,f)
 # exact J Gaussian IBP integrand; f has identically zero real-coordinate divergence.
 d=(f+g)/np.sqrt(v)[None];b=h*(al*(log<0)*np.sum(((f+g).conj()*grad).real,axis=1)-.5*al*np.sum((g.conj()*(G+H)).real,axis=1))
 return y/np.sqrt(v)[None],al,log<0,2*h*grad/np.sqrt(v)[None],tf-tr,tf-tr-ch,d,b,ch
def eval_cond(z,zm,S,pairs):
 e,o=feat_sector(z,S);em,om=qmean_sector(zm,S);Kp=[em.copy(),om.copy()];Jraw=[0.,0.];Js=[0.,0.];Rraw=[0.,0.];Rs=[0.,0.]
 for yy,al,ind,d,t,r,dJ,b,ch in pairs:
  ep,op=feat_sector(yy,S);de,do=derivative_ou(zm,yy-zm,d,S);je,jo=derivative(yy,dJ,S)
  for i,(fp,fm0,fx,dp,jp) in enumerate(((ep,em,e,de,je),(op,om,o,do,jo))):
   Kp[i]+=.5*((1-al)[:,None]*(fx-fm0)+(al*ind)[:,None]*dp)
   Jraw[i]+=.5*(al*t)[:,None]*fp
   js=.5*(h*al[:,None]*jp+b[:,None]*fp);Js[i]+=js
   Rraw[i]+=.5*(al*r)[:,None]*fp;Rs[i]+=js-.5*(al*ch)[:,None]*fp
 return Kp,Jraw,Js,Rraw,Rs
def audit(trial,dual,root,lg=9):
 Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));sw=0.
 # each leg × J/R × residual estimator raw/Stein × even/odd × 3 recurrences × 3 moments
 sums0=np.zeros((3,2,2,2,3,3));pr=np.zeros((3,2,3,2));er=np.zeros((3,2,3,3));jvol=np.zeros((3,2,2))
 for st in range(0,len(Z),16):
  zz=Z[st:st+16];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];pairs=[]
  for j in range(2):
   v0=math.sqrt(2*h)*realvec(zz[:,123*(j+1):123*(j+2)])
   pairs.append([cond(x,G,f,U,m+v0),cond(x,G,f,U,m-v0)])
  for l,S in enumerate(sectors):
   for rid in rotids:
    e,o=feat_sector(z[:,rid],S);S0=[e,o]
    cs=[eval_cond(z[:,rid],zm[:,rid],S,[(yy[:,rid],al,ind,d[:,rid],t,r,dJ[:,rid],b,ch) for yy,al,ind,d,t,r,dJ,b,ch in pair]) for pair in pairs]
    AA=trial[f'{l}_1_AA'];BB=trial[f'{l}_1_OO'];scale=S['a_scale']*S['b_scale']
    prop=[AA,BB];pscale=[S['a_scale'],S['b_scale']]
    E=[]
    for p in range(2):
     A=prop[p];E.append([(cc0[0][p]@A[:3].T-S0[p]@A[1:4].T)/pscale[p] for cc0 in cs])
     e1,e2=E[p];ss=np.stack((.5*(abs(e1)**2+abs(e2)**2),.5*(abs(e1)**4+abs(e2)**4),(e1.conj()*e2).real),axis=-1)
     er[l,p]+=np.einsum('n,nij->ij',w,ss)/len(rotids)
    for jj,name in enumerate(('J','R')):
     D=dual[f'{l}_{name}_D'];F=dual[f'{l}_{name}_F'];dvec=[D,F]
     for p in range(2):
      # Signed one-step correction uses full real conditional K, same fixed dual (not assumed zero).
      dual_eval=(S0[p]@dvec[p][:3].T)/(pscale[1-p])
      for qq in range(3):
       e1,e2=E[p];s1=np.sum(w*(e1[:,qq].conj()*dual_eval[:,qq]).real);s2=np.sum(w*(e2[:,qq].conj()*dual_eval[:,qq]).real)
       pr[l,jj,qq,p]+=(s1+s2)/2/len(rotids)
     for meth in range(2):
      ixop=1+2*jj+meth
      for p in range(2):
       A=dvec[p];B=prop[1-p];res=[]
       for cc0 in cs:
        # J* and R* equal negative J/R on other sector.
        sig=1 if p==0 else -1
        val=sig*cc0[ixop][1-p]@B[2::-1].T+cc0[0][p]@A[1:].T-S0[p]@A[:3].T
        res.append(val/pscale[1-p])
       r1,r2=res;ss=np.stack((.5*(abs(r1)**2+abs(r2)**2),.5*(abs(r1)**4+abs(r2)**4),(r1.conj()*r2).real),axis=-1)
       sums0[l,jj,meth,p]+=np.einsum('n,nij->ij',w,ss)/len(rotids)
 return dict(root=root,nodes=len(Z),prop_residual_display=er[:,:2]/sw,dual_residual_display=sums0/sw,signed_corrections_display=pr/sw)
def run():
 trial=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz')
 dual=fit(trial);print('frozen R fit/r²',dual['r2'],'circ',[float(dual[f'{l}_circ_R']/(S['a_scale']*S['b_scale']))for l,S in enumerate(sectors)],flush=True)
 out=[]
 for root in (8751,8752):
  rr=audit(trial,dual,root);out.append(rr)
  with open(HERE/'MH_WEAK_B_DUAL_RESIDUAL.json','w')as f:json.dump(dict(scope='mathematical static audit, not a population certificate',r2=dual['r2'],runs=out),f,default=lambda x:x.tolist(),indent=2)
  print(root,'correction',np.einsum('l,ljkp->j',cw,rr['signed_corrections_display']),flush=True)
if __name__=='__main__':run()
