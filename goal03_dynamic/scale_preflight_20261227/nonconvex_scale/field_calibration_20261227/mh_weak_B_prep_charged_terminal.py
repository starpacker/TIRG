"""Preparation short propagation terminal duals h_trial*a,b: exact charged polynomial enrichment.
Static mathematical source/conditional Gaussian quadrature; no actual trajectories or population sign certificate.
"""
from mh_weak_B_prep_krylov import *
def innerc(poly,q):return sum(c*q.get(t,0.)*norm(t)for t,c in poly.items())
def packc(E,kg=False):
 out=defaultdict(lambda:np.zeros(len(E)))
 for j,p in enumerate(E):
  for t,c in p.items():
   if kg:c*=np.prod(D0[list(t)]) 
   for k,n in unwick(t).items():out[k][j]+=c*n
 pre=[]
 for d in range(1,6):
  ts=[t for t,c in out.items()if len(t)==d and np.max(abs(c))>1e-20]
  pre.append((np.array(ts,dtype=int).reshape(-1,d),np.array([out[t]for t in ts]).reshape(-1,len(E))))
 return pre
def evc(z,pre):
 out=np.zeros((len(z),pre[0][1].shape[1]),complex)
 for t,c in pre:
  if len(t):
   tmp=np.ones((len(z),len(t)),complex)
   for j in range(t.shape[1]):tmp*=z[:,t[:,j]]
   out+=tmp@c
 return out
def build(tr,ss=(0,1,3)):
 H=defaultdict(float)
 for co,p in zip(tr['hcontrolled'],base_maps()):
  for t,c in p.items():H[t]+=co*c
 # terminal even = -h b; odd = h a, in normalized coordinates
 out=[]
 for l,S in enumerate(sectors):
  stages=[]
  for p,bas in enumerate(([{tuple(t):1.}for t in S['pairs']],S['o_maps'])):
   prim=(S['rid'],)if p==0 else tuple(S['pairs'][S['ia']]);target=defaultdict(float)
   for t,c in H.items():
    for k,d in wickprod(t,prim).items():target[k]+=c*d*(-1 if p==0 else 1)
   bc=np.array([innerc(target,k)/innerc(k,k)for k in bas]);perp=defaultdict(float,target)
   for c,k in zip(bc,bas):
    for t,d in k.items():perp[t]-=c*d
   ts=[t for t,c in perp.items()if abs(c)>1e-21];cs=np.array([perp[t]for t in ts]);nn=np.array([norm(t)for t in ts]);la=np.array([np.prod(D0[list(t)])for t in ts])
   P=np.array([la**s for s in ss]).T;G=P.T@((cs*cs*nn)[:,None]*P);orth=[]
   for i in range(len(ss)):
    b=np.eye(len(ss))[i]
    for u in orth:b-=u*(u@G@b)
    n0=math.sqrt(max(0,b@G@b))
    if n0>math.sqrt(G[0,0])*1e-6:orth.append(b/n0)
   U=np.array(orth).T;C=cs[:,None]*(P@U);assert np.max(abs(C.T@(nn[:,None]*C)-np.eye(C.shape[1])))<1e-7
   E=[{t:c for t,c in zip(ts,C[:,j])if abs(c)>1e-20}for j in range(C.shape[1])];GX=C.T@((nn*(1-la))[:,None]*C)
   bc=np.r_[bc,np.sqrt(G[0,0]),np.zeros(len(E)-1)]
   stages.append(dict(pre=packc(E),kg=packc(E,True),ref_D=GX,terminal=bc,nb=len(bas),ne=len(E),norm=math.sqrt(innerc(target,target)),perp=math.sqrt(G[0,0])))
  out.append(stages)
 return out
def ext(z,S,B,p):
 f=feat_sector(z,S)[p];return np.column_stack((f,evc(z,B['pre'])))
def fit(tr,Bs,root=78201,lg=9):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));ms=[[None]*2 for _ in range(3)];sw=0.
 # Four rotations would overburden the 6 polynomial matrices: use fixed first two orientations, no selection.
 for st in range(0,len(Z),8):
  x,y,w,alp,_t,_tr,yg,_tg,_trg=sample(Z[st:st+8])
  x=x/np.sqrt(v)[None];y=y/np.sqrt(v)[None];yg=yg/np.sqrt(v)[None]
  sw+=sum(w)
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
    V=U/np.sqrt(sv);lam=eigh(V.T@D@V,eigvals_only=True);attempt.append([c,float(min(sv)),float(min(lam))])
    if min(lam)>=-1e-8 and max(lam)<=2+1e-8:break
   assert min(lam)>=-1e-8 and max(lam)<=2+1e-8
   K0=np.eye(nb+ne)-solve(M,D,assume_a='pos');T=np.zeros((4,nb+ne));T[3]=B['terminal']
   for i in range(2,-1,-1):T[i]=K0@T[i+1]
   rows.append(dict(T=T,control=c,attempts=attempt,lambda_range=(float(min(lam)),float(max(lam)))))
  out.append(rows)
 return out
def audit(tr,Bs,T,root,lg=8):
 Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));sw=0.
 er=np.zeros((3,2,4,3));qr=np.zeros((3,2,3,3));sg=np.zeros((3,2,4))
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];pairs=[];yGs=[]
  for j in range(2):
   eta=realvec(zz[:,123*(j+1):123*(j+2)]);pair=[];gps=[]
   for sig in (1,-1):
    y=m+sig*math.sqrt(2*h)*eta;yg=D0[None]*x+sig*np.sqrt(sig2)[None]*eta
    pair.append(cond(x,G,f,U,y));gps.append(yg/np.sqrt(v)[None])
   pairs.append(pair);yGs.append(gps)
  for l,S in enumerate(sectors):
   for rid in rotids[:2]:
    E,O=feat_sector(z[:,rid],S);cs=[eval_cond(z[:,rid],zm[:,rid],S,[(yy[:,rid],al,ind,d[:,rid],t,r,dJ[:,rid],b,ch)for yy,al,ind,d,t,r,dJ,b,ch in pair])for pair in pairs]
    for p,B in enumerate(Bs[l]):
     scale=[S['a_scale'],S['b_scale']][p];dscale=[S['b_scale'],S['a_scale']][p]
     P=tr[f'{l}_1_{("AA","OO")[p]}'];F0=[E,O][p];e1=(cs[0][0][p]@P[:4].T-F0@P[1:].T)/scale;e2=(cs[1][0][p]@P[:4].T-F0@P[1:].T)/scale
     fx=evc(z[:,rid],B['pre']);kg=evc(z[:,rid],B['kg']);Fext=np.column_stack((F0,fx));Dt=T[l][p]['T']
     R=[]
     for j in range(2):
      kp=kg.copy()
      for (yy,al,*_),yg in zip(pairs[j],yGs[j]):
       ey=evc(yy[:,rid],B['pre']);eg=evc(yg[:,rid],B['pre'])
       kp+=.5*(al[:,None]*(ey-fx)-(eg-fx))
      Keh=np.column_stack((cs[j][0][p],kp));R.append((Keh@Dt[1:].T-Fext@Dt[:3].T)/dscale)
     r1,r2=R
     er[l,p]+=np.einsum('n,nij->ij',w,np.stack((.5*(abs(e1)**2+abs(e2)**2),.5*(abs(e1)**4+abs(e2)**4),(e1.conj()*e2).real),axis=-1))/2
     qr[l,p]+=np.einsum('n,nij->ij',w,np.stack((.5*(abs(r1)**2+abs(r2)**2),.5*(abs(r1)**4+abs(r2)**4),(r1.conj()*r2).real),axis=-1))/2
     sg[l,p]+=np.sum(w[:,None]*(.5*(e1+e2).conj()*(Fext@Dt.T)/dscale).real,axis=0)/2
 er/=sw;qr/=sw;sg/=sw
 price=sum(abs(cw[l])*sum(np.sqrt(er[l,p,i,0])*sum(np.sqrt(qr[l,p,i:,0])) for p in range(2)for i in range(3))for l in range(3))
 signed=float(np.einsum('l,lpi->',cw,sg))
 return dict(root=root,nodes=len(Z),prop=er,dual=qr,signed=sg,product_display=float(price),signed_total=signed)
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');B=build(tr)
 print('terminal norms',[[[b['norm'],b['perp'],b['ne']]for b in bs]for bs in B],flush=True)
 T=fit(tr,B);print('fit fractions',[[t['control']for t in ts]for ts in T],flush=True)
 out=[]
 for root in (8751,8752):
  r=audit(tr,B,T,root);out.append(r);print(root,'prep propagation signed',r['signed_total'],'product',r['product_display'],flush=True)
  (HERE/'MH_WEAK_B_PREP_CHARGED_TERMINAL.json').write_text(json.dumps(dict(scope='actual mathematical coupled conditional quadrature; terminal prep dual; not a population certificate',norms=[[[b['norm'],b['perp'],b['ne']]for b in bs]for bs in B],fit=[[{k:v for k,v in t.items()if k!='T'}for t in ts]for ts in T],runs=out),default=lambda x:x.tolist(),indent=2)+'\n')
