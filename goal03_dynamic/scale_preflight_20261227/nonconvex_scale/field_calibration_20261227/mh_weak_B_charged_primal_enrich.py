"""Physically derived charged polynomial enrichment for actual four-step MH primal propagation.
Only mathematical static input quadratures; not new physical trajectories.
"""
from mh_weak_B_prep_charged_terminal import *
def Gnorm(r):
 """Exact Wick polynomial for physical conservative G_r/sqrt(v_r)."""
 out=defaultdict(float);out[(r,)]=float(Q[r])
 for p in range(123):
  for q in range(123):
   k=ix.get(tuple(W[r]-W[p]-W[q]))
   if k is None:continue
   t=(p,q,k);c=np.sqrt(v[p]*v[q]*v[k]/v[r])/6
   out[key(t)]+=c
   for i,j,l in ((p,q,k),(p,k,q),(q,k,p)):
    if i+j==122:out[(l,)]+=c
 return out
def mulpoly(A,B):
 out=defaultdict(float)
 for t,c in A.items():
  for u,d in B.items():
   for s,m0 in wickprod(t,u).items():out[s]+=c*d*m0
 return out
def plus(*pairs):
 out=defaultdict(float)
 for p,c in pairs:
  for t,d in p.items():out[t]+=c*d
 return out
def orthog(c,base,extra):
 c=defaultdict(float,c)
 for p in base+extra:
  s=innerc(c,p)/innerc(p,p)
  for t,k in p.items():c[t]-=s*k
 n2=innerc(c,c)
 if n2<1e-14:return None
 n=math.sqrt(n2)
 return {t:q/n for t,q in c.items()if abs(q/n)>1e-18}
def make():
 # Gate dependence may vary with weighted radial energy; derive generic candidate polynomial factors from actual drift.
 rad1=defaultdict(float);rad2=defaultdict(float)
 for i in range(123):
  rad1[key((i,122-i))]+=v[i]
  rad2[key((i,122-i))]+=Q[i]*Q[i]*v[i]
 results=[]
 for l,S in enumerate(sectors):
  r=S['rid'];p,q=S['pairs'][S['ia']]
  Gr=Gnorm(r);Gp=Gnorm(p);Gq=Gnorm(q)
  A0=plus((mulpoly({(int(p),):1},Gq),-1),(mulpoly({(int(q),):1},Gp),-1))
  candidates=[[A0], [mulpoly(Gr,rad1),mulpoly(Gr,rad2)]]
  stages=[]
  for j,cs in enumerate(candidates):
   base=[{tuple(t):1.}for t in S['pairs']] if j==0 else S['o_maps']
   E=[]
   for c in cs:
    for s in (0,2,4) if j==0 else (0,3):
     d={t:val*np.prod(D0[list(t)])**s for t,val in c.items()}
     o=orthog(d,base,E)
     if o is not None:E.append(o)
   GX=np.array([[sum(c*q0.get(t,0.)*norm(t)*(1-np.prod(D0[list(t)]))for t,c in p0.items())for q0 in E]for p0 in E])
   stages.append(dict(pre=packc(E),kg=packc(E,True),ref_D=GX,nb=len(base),ne=len(E)))
  results.append(stages)
 return results
def train(Bs,root=78211,lg=10):
 # same empirical Galerkin form as terminal enrichment; extended primal initial e1/e_a exactly represented.
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));ms=[[None]*2 for _ in range(3)];sw=0.
 for st in range(0,len(Z),8):
  x,y,w,alp,_t,_tr,yg,_tg,_trg=sample(Z[st:st+8]);x=x/np.sqrt(v)[None];y=y/np.sqrt(v)[None];yg=yg/np.sqrt(v)[None];sw+=sum(w)
  for l,S in enumerate(sectors):
   for p,B in enumerate(Bs[l]):
    for rid in rotids[:2]:
     f=ext(x[:,rid],S,B,p);fy=ext(y[:,rid],S,B,p);fg=ext(yg[:,rid],S,B,p)
     m,d=cov(f,fy,w,w*alp/2);mg,dg=cov(f,fg,np.ones(len(x)),np.ones(len(x))/2)
     vals=[m.real/2,d.real/2,mg.real/2,dg.real/2];ms[l][p]=sums(ms[l][p],vals)
 out=[]
 for l,S in enumerate(sectors):
  rows=[]
  for p,B in enumerate(Bs[l]):
   m,d,mg,dg=ms[l][p];nb,ne=B['nb'],B['ne'];Mr=np.zeros((nb+ne,nb+ne));Dr=Mr.copy()
   baseM=S['em']if p==0 else S['om'];baseD=S['ed']if p==0 else S['od'];Mr[:nb,:nb]=np.diag(baseM);Dr[:nb,:nb]=np.diag(baseM*baseD);Mr[nb:,nb:]=np.eye(ne);Dr[nb:,nb:]=B['ref_D']
   Mc=m/sw-mg/len(Z)+Mr;Dc=d/sw-dg/len(Z)+Dr;attempt=[]
   for c in (1.,.75,.5,.25,0.):
    M=(1-c)*m/sw+c*Mc;D=(1-c)*d/sw+c*Dc;M=(M+M.T)/2;D=(D+D.T)/2;sv,U=eigh(M)
    if min(sv)<=0:attempt.append([c,float(min(sv)),None]);continue
    V=U/np.sqrt(sv);lam=eigh(V.T@D@V,eigvals_only=True);attempt.append([c,float(min(sv)),float(min(lam)),float(max(lam))])
    if min(lam)>=-1e-8 and max(lam)<=2+1e-8:break
   assert min(lam)>=-1e-8 and max(lam)<=2+1e-8
   K0=np.eye(nb+ne)-solve(M,D,assume_a='pos');P=np.zeros((5,nb+ne));P[0,S['ia'] if p==0 else 0]=1
   for j in range(4):P[j+1]=K0@P[j]
   rows.append(dict(P=P,control=c,attempts=attempt,lamrange=(float(min(lam)),float(max(lam)))))
  out.append(rows)
 return out
def audit(old,Bs,T,root,lg=9):
 Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));sw=0.;ss=np.zeros((3,2,2,4,3));f2=np.zeros(2);change=0.
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];pairs=[];yGs=[]
  for j in range(2):
   eta=realvec(zz[:,123*(j+1):123*(j+2)]);pair=[];gps=[]
   for sig in (1,-1):
    y=m+sig*math.sqrt(2*h)*eta;yg=D0[None]*x+sig*np.sqrt(sig2)[None]*eta
    pair.append(cond(x,G,f,U,y));gps.append(yg/np.sqrt(v)[None])
   pairs.append(pair);yGs.append(gps)
  F=np.zeros((len(x),2))
  for l,S in enumerate(sectors):
   for rid in rotids[:2]:
    E,O=feat_sector(z[:,rid],S);cs=[eval_cond(z[:,rid],zm[:,rid],S,[(yy[:,rid],al,ind,d[:,rid],t,r,dJ[:,rid],b,ch)for yy,al,ind,d,t,r,dJ,b,ch in pair])for pair in pairs]
    pred=[]
    for p,B in enumerate(Bs[l]):
     scale=S['a_scale']if p==0 else S['b_scale'];F0=[E,O][p];P=old[f'{l}_1_{("AA","OO")[p]}']
     e1=(cs[0][0][p]@P[:4].T-F0@P[1:].T)/scale;e2=(cs[1][0][p]@P[:4].T-F0@P[1:].T)/scale
     ss[l,p,0]+=np.einsum('n,nij->ij',w,np.stack((.5*(abs(e1)**2+abs(e2)**2),.5*(abs(e1)**4+abs(e2)**4),(e1.conj()*e2).real),axis=-1))/2
     fx=evc(z[:,rid],B['pre']);kg=evc(z[:,rid],B['kg']);Fext=np.column_stack((F0,fx));Pn=T[l][p]['P'];R=[]
     for j in range(2):
      kp=kg.copy()
      for (yy,al,*_),yg in zip(pairs[j],yGs[j]):
       ey=evc(yy[:,rid],B['pre']);eg=evc(yg[:,rid],B['pre']);kp+=.5*(al[:,None]*(ey-fx)-(eg-fx))
      Keh=np.column_stack((cs[j][0][p],kp));R.append((Keh@Pn[:4].T-Fext@Pn[1:].T)/scale)
     r1,r2=R;ss[l,p,1]+=np.einsum('n,nij->ij',w,np.stack((.5*(abs(r1)**2+abs(r2)**2),.5*(abs(r1)**4+abs(r2)**4),(r1.conj()*r2).real),axis=-1))/2
     pred.append((F0@P[4],Fext@Pn[4]))
    for j in range(2):
     F[:,j]+=cw[l]*(E[:,S['ia']].conj()*pred[1][j]-pred[0][j].conj()*O[:,0]).real/(2*S['a_scale']*S['b_scale'])
  f2+=w@(F*F);change+=w@((F[:,1]-F[:,0])**2)
 ss/=sw;return dict(root=root,nodes=len(Z),residuals=ss,F_L2=np.sqrt(f2/sw),F_change_L2=math.sqrt(change/sw))
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');B=make();print('extra dimensions',[[x['ne']for x in b]for b in B],flush=True)
 T=train(B);print('control',[[x['control']for x in t]for t in T],flush=True);out=[]
 for root in (8751,8752):
  r=audit(tr,B,T,root);out.append(r)
  ep=np.sqrt(r['residuals'][:,:,:, :,0]);print(root,'sum four-step L2 per leg old/new',ep.sum(3).tolist(),'F change',r['F_change_L2'],flush=True)
  (HERE/'MH_WEAK_B_CHARGED_PRIMAL_ENRICH.json').write_text(json.dumps(dict(scope='actual kernel mathematical static conditional quadrature; charged primal residual development not a population certificate',dimensions=[[x['ne']for x in b]for b in B],fit=[[{k:v for k,v in t.items()if k!='P'}for t in ts]for ts in T],runs=out),default=lambda x:x.tolist(),indent=2)+'\n')
