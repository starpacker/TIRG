from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research245/run.py').read_text().split('def make')[0])
out=root/'research248'
s=(root/'research220/shear.py').read_text()
exec(s[s.index('def L'):s.index('records=[]',s.index('def L'))])
def align(x,e):
 u=(freq-1)**2*x
 norm=np.sqrt(dot(u,u))
 u=u/np.where(norm,norm,1)[:,None,None,None]
 u[:,0,0,0]-=(norm>0)
 return e-dot(u,e)[:,None,None,None]*u
def bridge(st,t,eps,y,h):
 m=(zero(st)[0]+zero(st)[-1])/2
 def grid(a):
  if h==0 or abs(a-m)>1.6:return np.zeros(1)
  return h*np.arange(np.ceil((m-1.6-a)/h),np.floor((m+1.6-a)/h)+1)
 x=grid(zero(st)[0])
 no=t.sum()==0
 if no:x=np.zeros(1)
 f=edge(st[:-1],st[1:]);r=edge(st[1:],st[:-1])
 init=-np.polynomial.polynomial.polyval(x,f[-1][0])
 off=init.max()
 W=np.repeat(np.diag(np.exp(init-off))[None,:,:],4,axis=0)
 mass=np.full(4,off)
 start=x
 for j in range(112):
  if t[j]:
   b=grid(zero(st)[j+1])
   l,s1,L1,H=ev(f,j,x[:,None],b[None,:])
   p,s2,L2,G=ev(r,j,b[None,:],x[:,None])
   ref=l+np.minimum(H-G+p-l,0)
  else:
   X=np.broadcast_to(st[j],(len(x),*st[j].shape)).copy()
   X[:,0,0,0]+=x
   drift,F,H=mix_front(X)
   E=np.broadcast_to(eps[j],X.shape)
   Y=X+d*drift+E
   c,_,G=mix_front(Y)
   v=X-Y-d*c
   with np.errstate(divide='ignore'):
    ref=np.log(-np.expm1(np.minimum(H-G+(dot(E,E)-dot(v,v))/(4*d),0)))
   s1=s2=g*dot(E,F)/2
   L1=L2=g*g*d*dot(F,F)/4
  mat=np.stack([ref+(sign*s-M if active else 0) for s,M,active in [(s1,L1,j<64),(s2,L2,j>=48)] for sign in (1,-1)])
  scale=np.max(mat.reshape(4,-1),1)
  if not np.isfinite(scale).all():return np.full(4,-np.inf)
  if t[j]:
   W=W@np.exp(mat-scale[:,None,None])
   x=b
  else:W*=np.exp(mat-scale[:,None])[:,None,:]
  den=W.sum((1,2))
  if not np.all(den>0):return np.full(4,-np.inf)
  W/=den[:,None,None]
  mass+=scale+np.log(den)
 assert len(start)==len(x) and abs(start+x[::-1]).max()<1e-10
 camera=-np.sum(abs(st[(FR[:,None],*ix)]-y)**2/anchor['var'])
 with np.errstate(divide='ignore'):
  return mass+np.log(np.trace(W[:,:,::-1],axis1=1,axis2=2))+camera
def group(x,t,z,y):
 a=L(t,y)
 w=x-a
 u=w[np.r_[True,t]]
 c=(u[0]+u[-1]+d*freq*u[1:-1].sum(0))/(2+d*freq*(len(u)-2)) if len(u)>1 else u[0].copy()
 q=np.array([10,19,46])
 p=2/q/anchor['var']
 den=2+d*q*(len(u)-2)
 if len(u)>1:c[ix]=(c[ix]*den+p*w[(FR[:,None],*ix)].sum(0))/(den+5*p)
 c[-1,[0,-1,-2],0]=c[ix].conj()
 c[0,0,0]=(w[0,0,0,0]+w[-1,0,0,0])/2
 for flip in (0,1):
  for step in (1,-1):
   new=(2*c-w if flip else w)[::step]+L(t[::step],y)
   zz=z.copy()
   zz[~t]=align(new[::step][:-1][~t],align(x[:-1][~t],z[~t]))
   yield new,t[::step],zz[::step],y
for k,(X,Z,U,film,S) in enumerate(paths):
 states,prop,flags=get(X,Z,U)
 for i in range(4):
  j=4*k+i
  x,t,z,y=states[:,i],flags[:,i],prop[:,i],anchor['y'][j]
  if (out/f'g{j}.npy').exists():continue
  reps=list(group(x,t,z,y))
  vals=np.array([[bridge(*rr,h) for rr in reps] for h in (0,.1,.05)])
  rr=calc(x,z,t,y)[0][0]
  assert abs(logsumexp(vals[0,0,:2])-logsumexp(vals[0,0,2:])-rr[0]+rr[1])<1e-8
  np.save(out/f'g{j}.npy',vals)
  print(j,logsumexp(vals[:,:,:2],(1,2))-logsumexp(vals[:,:,2:],(1,2)),flush=True)
