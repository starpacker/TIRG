"""Actual prepare signed residual aggregation using frozen H trial, Gaussian dual.
Math static quadrature only. Preserve full cubic physical orbit projection."""
from mh_weak_B_prep_krylov import *
def grouped(F):
 groups=defaultdict(dict);K0=np.rint((1-D0)/h-1.7).astype(int)
 for t,c in F.items():groups[tuple(sorted(K0[list(t)]))][t]=c
 es=list(groups.values());lam=np.array([np.prod([1-h*(q+1.7)for q in k])for k in groups]);return es,lam
def coeff_times(lam):
 T=np.zeros((61,len(lam)));ww=np.zeros(60);ww[[47,51,55,59]]=.25
 for j in range(59,-1,-1):T[j]=T[j+1]*lam+ww[j]
 return T,ww
def run(tr,ep,kg,lam,root,lg=9):
 M,D,b=[tr[k]for k in ('h_M','h_D','h_b')];Kh=np.eye(len(b0))-solve(M,D,assume_a='pos');bh=solve(M,b,assume_a='pos');H=np.zeros((61,len(b0)))
 for j in range(60):H[j+1]=Kh@H[j]+bh
 T,wt=coeff_times(lam);Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));sw=0.;sums=np.zeros(9);r2=np.zeros((60,3));q2=np.zeros((60,3))
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w);z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None]
  h0=feat(x);F=ev(z,ep);Fk=F*lam[None];HH=h0@H.T;TT=F@T.T
  static=np.sum((HH[:,:60]-HH[:,1:])*TT[:,:60],axis=1)
  R=[];Q=[];pol=[]
  for k in (1,2):
   eta=realvec(zz[:,123*k:123*(k+1)]);pairs=[];dxs=[];correct=np.zeros_like(F)
   for sg in (1.,-1.):
    y=m+sg*math.sqrt(2*h)*eta;yg=D0[None]*x+sg*np.sqrt(sig2)[None]*eta;cc=cond(x,G,f,U,y);alpha=cc[1];pairs.append(cc)
    zy=y/np.sqrt(v)[None];fy=ev(zy,ep);fg=ev(yg/np.sqrt(v)[None],ep);hy=feat(y);dH=(hy-h0)@H[:60].T;dT=(fy-F)@T[:60].T
    ty=.5*np.sum((f.conj()*(y-x+h*G)).real,axis=1);Gy,fy0,_,_=model(y);trv=.5*np.sum((fy0.conj()*(x-y+h*Gy)).real,axis=1)
    # Exact swap-symmetric increment polynomial; physical signed expectation requires all terms.
    q=.5*np.sum(((ty-trv)[:,None]-dH)*dT,axis=1)
    dxs.append(np.stack((q,alpha*q,(1-alpha)*q,q*q,(1-alpha)*q*q),axis=1))
    correct+=.5*(alpha[:,None]*(fy-F)-(fg-F))
   cs=eval_cond(z,zm,Sinv,pairs);Kbase=cs[0][1].real;source=-.5*sum(b0 for yy,al,ind,d,t,r,dJ,b0,ch in pairs)
   R.append(Kbase@H[:60].T-h0@H[1:].T+source[:,None]);Q.append(correct@T[1:].T)
   pol.append(.5*(dxs[0]+dxs[1]))
  pp=.5*(pol[0]+pol[1]);R1,R2=R;Q1,Q2=Q
  sums+=w@np.column_stack((static,pp,static+pp[:,0],static+pp[:,1],static**2)) if False else w@np.column_stack((static,pp,static+pp[:,0],static+pp[:,1],(static+pp[:,0])**2))
  r2+=np.einsum('n,nij->ij',w,np.stack((.5*(R1**2+R2**2),R1*R2,.5*(R1**4+R2**4)),axis=-1))
  q2+=np.einsum('n,nij->ij',w,np.stack((.5*(Q1**2+Q2**2),Q1*Q2,.5*(Q1**4+Q2**4)),axis=-1))
 vals=sums/sw;e=np.sqrt(r2[:,0]/sw);qq=np.sqrt(q2[:,0]/sw)
 row=dict(root=root,n=len(Z),static=float(vals[0]),ungated_joint=float(vals[1]),accepted_joint=float(vals[2]),rejected_joint=float(vals[3]),joint_Q_L2=float(np.sqrt(vals[4])),accepted_signed_total=float(vals[7]),ungated_signed_total=float(vals[6]),ungated_signed_sd=float(np.sqrt(max(0,vals[8]-vals[6]**2))),dual_cost_display=float(e@np.cumsum(qq[::-1])[::-1]),forward_sum_L2=float(e.sum()),dual_sum_L2=float(qq.sum()),symmetric_rejection_display=float(.5**.5*np.sqrt(.00883191115549*vals[4])))
 print(row,flush=True);return row
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');F=polynomial_F(tr,True);E,lam=grouped(F);ep=pack(E);kg=pack(E,True);print('groups',len(E), 'F keys',len(F),flush=True)
 rows=[run(tr,ep,kg,lam,r,9)for r in (66501,66502)]
 (HERE/'MH_WEAK_B_PREP_SIGNED_AGGREGATE.json').write_text(json.dumps(dict(scope='actual signed preparation residual aggregate, Gaussian reference dual, mathematical QMC diagnostics only',source_groups=len(E),rows=rows),indent=2)+'\n')
