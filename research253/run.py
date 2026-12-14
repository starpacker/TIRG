from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research245/run.py').read_text().split('def make')[0])
out=root/'research253'
# signed physical drive evaluated by exact cosh mixing
def central(X,e,t):
 b,F,H=mix_front(X)
 delta=np.diff(X,axis=0)
 vals=[]
 for i in range(2):
  if i==0:
   f=F[:-1];u=delta-d*b[:-1]
  else:
   f=F[1:];u=-delta-d*b[1:]
  u=np.where(t[:,None,None,None],u,e)
  vals.append((X[i*16],F[i*16],g*dot(f,u).sum()/2,g*g*d*dot(f,f).sum()/4))
 return vals
def reverse(x,e,t,U):
 b,_,H=mix_front(x)
 v=-np.diff(x,axis=0)-d*b[1:]
 A=H[:-1]-H[1:]+(dot(e,e)-dot(v,v))/(4*d)
 return (np.where(t[:,None,None,None],v,e)[::-1]/np.sqrt(2*d),np.where(t,U-A,U)[::-1])
def warp(data,z,inverse,mode):
 _,f,S,B=data
 norm=np.sqrt(dot(f[None],f[None])[0])
 if norm==0:return z,0.
 unit=f/(np.sqrt(len(z))*norm)
 a=dot(z,unit[None]).sum()
 r=min(.7,g*np.sqrt(len(z)*d/2)*norm)*mode
 scale=1/np.sqrt(1-r*r)
 shift=-r*S*scale**2
 if inverse:
  b=(a-shift)/scale
  jac=np.log(scale)+(b*b-a*a)/2
 else:
  b=a*scale+shift
  jac=np.log(scale)+(a*a-b*b)/2
 return z+(b-a)*unit,jac
def evaluate(data,z,U):
 x,_,S,B=data
 X=x.copy()
 b,F,H=mix_front(X)
 for j in range(len(z)):
  e=z[j]*np.sqrt(2*d)
  Y=X+d*b+e
  v,G,J=mix_front(Y)
  rev=X-Y-d*v
  A=H-J+(dot(e,e)-dot(rev,rev))/(4*d)
  take=U[j]<np.minimum(A,0)
  f=np.where(take[:,None,None,None],G,F)
  u=np.where(take[:,None,None,None],rev,e)
  S=S+g*dot(f,u)/2
  B=B+g*g*d*dot(f,f)/4
  for w,a in [(X,Y),(b,v),(F,G),(H,J)]:w[take]=a[take]
 return np.logaddexp(S,-S)-np.log(2)-B
def batch(ds):
 return tuple(np.stack(v) for v in zip(*ds))
records=[]
for k,(X,Z,U,film,S) in enumerate(paths):
 st,prop,flags=get(X,Z,U)
 for i in range(4):
  j=4*k+i
  st0,e,t,un=st[:,i],prop[:,i],flags[:,i],U[:,i]
  ds=central(st0[48:65],e[48:64],t[48:64])
  wing=[reverse(st0[:49],e[:48],t[:48],un[:48,i] if un.ndim>1 else un[:48]),(e[64:]/np.sqrt(2*d),un[64:])]
  raw=np.array(S)[:,i]
  logs=np.logaddexp(raw[::2]*g,-raw[::2]*g)-np.log(2)-raw[1::2]*g*g/2
  y=anchor['y'][j]
  c=-np.sum(abs(film[i]-y)**2/anchor['var'])+np.sum(abs(film[i][::-1]-y)**2/anchor['var'])
  for mode in [0,1]:
   items=[]
   for b in [0,1]:
    z,u=wing[b]
    seed,J=warp(ds[b],z,True,mode)
    for a in [0,1]:
     zz,jac=warp(ds[a],seed,False,mode)
     if a==b:
      assert np.max(abs(z-zz))<1e-10 and abs(J-jac)<1e-10
     items.append((ds[a],zz,u,jac))
   val=evaluate(batch([q[0] for q in items]),np.stack([q[1] for q in items],axis=1),np.stack([q[2] for q in items],axis=1))
   assert np.max(abs(val[::3]-logs))<1e-8,(val,logs)
   a=(val+np.array([q[3] for q in items])).reshape(2,2)
   kappa=np.tanh((a[:,0]-a[:,1])/2)
   s=kappa*np.tanh(c/2)
   cost=2*s*np.arctanh(s)
   prob=np.exp(logs-logsumexp(logs))
   records.append([j,mode,*logs,c,*a.ravel(),*kappa,*cost,prob@cost])
  np.savetxt(out/'raw.txt',records)
  print(j,records[-2][-1],records[-1][-1],flush=True)

