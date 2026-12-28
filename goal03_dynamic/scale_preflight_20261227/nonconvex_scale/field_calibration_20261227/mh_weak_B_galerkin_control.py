"""Gaussian Wick control for true passive MH B triad linear response.
Static mathematical cubature; no physical acquisition or population certificate."""
from mh_weak_B_passive_galerkin import *
a=.7;v=1/(Q+a);D0=1-h*(Q+a);sig2=v*(1-D0**2)
# For cubic Wick monomials subtract every internal pairing.
nwick=np.array([sum(int(i==122-j)+int(i==122-k)+int(j==122-k) for i,j,k in groups[key])/len(groups[key]) for key in keys])
def feat(x):
 z=x*np.sqrt(Q+a)[None];f=np.add.reduceat((z[:,i]*z[:,j]*z[:,k]).real,starts,axis=1)/counts
 return np.column_stack((z[:,61].real,f-z[:,61,None].real*nwick[None]))
def stat(m,f,fy,w,alpha,tf,tr):
 wa=w*alpha/2;df=fy-f;return f.T@((w-wa)[:,None]*f)+fy.T@(wa[:,None]*fy),df.T@(wa[:,None]*df),df.T@(wa*(tf-tr))
lam=np.array([1-D0[61]]+[1-np.prod([1-h*(1+9*q+a) for q in key]) for key in keys])
M0=np.diag(np.r_[1,6/counts]);Dg=np.diag(np.diag(M0)*lam)
C0={}
for ii,jj,kk in triples:
 s=tuple(sorted([int(K[ii]//9),int(K[jj]//9),int(K[kk]//9)]))
 val=0.
 for q,r in ((jj,kk),(ii,kk),(ii,jj)):
  val+=2*(-.18*float(W[q]@W[r]))*D0[q]*D0[r]*v[q]*v[r]
 C0[s]=C0.get(s,0.)+h*val/np.sqrt(v[ii]*v[jj]*v[kk])
b0=np.r_[h*.02*np.sum(K*v)/np.sqrt(v[61]),[C0[key]/len(groups[key]) for key in keys]]
def run(root,lg):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg))
 mm=dd=bb=mg=dg=bg=None;sw=sw2=0.;ar=0.
 for st in range(0,len(Z),32):
  zz=Z[st:st+32];x=realvec(zz[:,:123])*np.sqrt(v)[None];eta=realvec(zz[:,123:]);G,f,U,quart=model(x)
  y=x-h*G+math.sqrt(2*h)*eta;Gy,fy,Uy,_=model(y)
  alpha=np.exp(np.minimum(0.,U-Uy-np.sum(abs(x-y+h*Gy)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h)))
  tf=.5*np.sum((f.conj()*(y-x+h*G)).real,axis=1);tr=.5*np.sum((fy.conj()*(x-y+h*Gy)).real,axis=1)
  w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24)
  fx=feat(x);Fy=feat(y);m,d,b=stat(len(x),fx,Fy,w,alpha,tf,tr)
  yg=D0[None]*x+np.sqrt(sig2)[None]*eta;Fyg=feat(yg);_,fyg,_,_=model(yg)
  tfg=h*np.sum((f.conj()*(yg-D0[None]*x)).real/sig2[None],axis=1);trg=h*np.sum((fyg.conj()*(x-D0[None]*yg)).real/sig2[None],axis=1)
  m2,d2,b2=stat(len(x),fx,Fyg,np.ones(len(x)),np.ones(len(x)),tfg,trg)
  mm=m if mm is None else mm+m;dd=d if dd is None else dd+d;bb=b if bb is None else bb+b
  mg=m2 if mg is None else mg+m2;dg=d2 if dg is None else dg+d2;bg=b2 if bg is None else bg+b2
  sw+=sum(w);sw2+=sum(w*w);ar+=w@alpha
 def solve(M,D,b):
  sv,U=eigh(M);assert sv.min()>0
  V=U/np.sqrt(sv);l,E=eigh(V.T@D@V)
  if l.min()<-1e-6 or l.max()>2+1e-6:return dict(status='unphysical empirical control matrix',lambda_min=float(l.min()),lambda_max=float(l.max()))
  c=E.T@V.T@b;obs=E.T@V.T@M[:,Bidx];rho=1-l
  def hs(t):return np.array([sum(r**j for j in range(t)) for r in rho])
  s=math.sqrt((Q[ix[(1,0,0)]]+a)*(Q[ix[(1,1,0)]]+a)*(Q[ix[(2,1,0)]]+a))
  return dict(status='development',lambda_min=float(l.min()),lambda_max=float(l.max()),initial=float(obs@c)/s,early=float(obs@(hs(48)*c))/s,late=float(obs@(hs(64)*c))/s,diff=float(obs@((hs(64)-hs(48))*c))/s)
 N=len(Z);raw=solve(mm/sw,dd/sw,bb/sw);cv=solve(mm/sw-mg/N+M0,dd/sw-dg/N+Dg,bb/sw-bg/N+b0);ref=solve(M0,Dg,b0);rawg=solve(mg/N,dg/N,bg/N)
 return dict(root=root,nodes=N,ESS=sw*sw/sw2,acceptance=ar/sw,real_raw=raw,real_control=cv,gaussian_exact=ref,gaussian_cubature=rawg,
 gaussian_mass_relative_error=float(np.linalg.norm(mg/N-M0)/np.linalg.norm(M0)),gaussian_source_relative_error=float(np.linalg.norm(bg/N-b0)/np.linalg.norm(b0)))
if __name__=='__main__':
 out=[]
 for root,lg in ((8351,12),(8352,12),(8353,13),(8354,13)):
  r=run(root,lg);out.append(r);print(json.dumps(r),flush=True);(HERE/'MH_WEAK_B_GALERKIN_CONTROL.json').write_text(json.dumps(dict(scope='true actual passive MH static pair cubature and exact Gaussian Wick AR-control; no physical trajectories or population certificate',runs=out),indent=2)+'\n')
