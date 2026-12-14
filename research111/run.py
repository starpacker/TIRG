from pathlib import Path
here=Path(__file__).resolve().parent
src=(here.parent/'research100/run.py').read_text().split("def house")[0]
p=(here.parent/'research020/reflect.py').read_text().split('base=np.load')[0]
p=p.replace('draw=load_capture(g)',"""from direction_affine_field import code
env=code('bounded_finite_drive.py','return X1,z,U,fil,S','return (X1,z,U,fil,S),(X0,zs,us,fwd,sc),sign,drive')
env['g']=g
draw=env['draw']""").replace('mixed,_,_=draw(rng,4)','mixed,fwd,flip,drive=draw(rng,4)').replace('paths.append(mixed)','paths.append((mixed,fwd,flip,drive))')
exec(src.split('exec(')[0])
exec(p)
from parity_reference import W,freq
exec(src[src.index('mask=np.zeros'):])
base=np.load(root/'out/steady/anchor.npz')
assert np.max(abs(np.concatenate(Y)-base['y']))<1e-10
std=np.sqrt(2*d)
src=(here.parent/'research110/run.py').read_text()
exec(src[src.index('from scipy.special'):src.index('src=src.replace')])
D=1-d*freq
frames=[48,52,56,60,64]
qv=freq[mask]
sc=np.sqrt(2*d*qv)
sn=np.sqrt(2*d/np.array([v[[10,19,46].index(q)] for q in qv]))
def lift(v):
 x=np.zeros((len(v),)+mask.shape,complex)
 x[:,mask]=v
 return x
def generate(x,z,u,drive):
 edges=[]
 for innovation,uniform in zip(z,u):
  b,F,H=mix_front(x)
  y=x+d*b+std*innovation
  c,G,J=mix_front(y)
  A=H-J+(dot(std*innovation,std*innovation)-dot(x-y-d*c,x-y-d*c))/(4*d)
  if uniform<min(A[0],0):
   edges.append((True,y));x=y
  else:
   w=std*innovation-d*drive*F
   edges.append((False,w/np.sqrt(dot(w,w))[0]))
 return edges
def reverse(x,edges):
 rev=[]
 for t,y in edges:
  rev.append((t,x if t else y))
  if t:x=y
 return x,rev[::-1]
def bridge(start,edges,Yread,source,targets,score=True):
 assert len(edges)==64
 m=len(targets)
 targets=np.asarray(targets)[:,None,None,None]
 sa=np.concatenate([np.full_like(targets,float(source),dtype=float),targets])
 x=start
 rhs=np.zeros((70,1,6),complex)
 rhs[0]=start[:,mask]*sc
 coeff=np.zeros((6,70))
 coeff[:,0]=1/sc
 A=np.zeros((6,5,70))
 innovations={}
 for j,(take,y) in enumerate(edges):
  if take:
   b,F,H=mix_front(x)
   innovations[j]=(1-mask)*(y-x-d*b-d*source*F)
   rhs[j+1]=(y-D*x)[:,mask]
   coeff*=(1-d*qv)[:,None];coeff[:,j+1]=1
   x=y
  if j+1 in frames:
   k=frames.index(j+1)
   A[:,k]=coeff
   A[:,k,65+k]=1/sn
   rhs[65+k]=(Yread[k]-x[:,mask])*sn
 def project(h):
  b=np.einsum('vij,jkv->vik',A,h)
  return np.einsum('vij,vik->jkv',A,np.linalg.solve(A@A.transpose(0,2,1),b))
 center=project(rhs)
 x=np.repeat((1-mask)*start+lift(center[0]/sc),2*m,axis=0)
 beta=np.zeros((70,2*m,6),complex)
 for j,(take,y) in enumerate(edges):
  if not take:continue
  b,F,H=mix_front(x)
  mu=x+d*b+d*sa*F
  beta[j+1]=(mu-D*x)[:,mask]
  x=(1-mask)*mu+innovations[j]+mask*D*x+lift(center[j+1])
 shift=beta[:,m:]-beta[:,:m]
 w=rhs+shift-project(shift)
 assert np.max(abs(project(w)-center))<1e-10
 newstart=(1-mask)*start+lift(w[0]/sc)
 x=np.concatenate([start,newstart])
 signs=np.r_[source,targets.ravel()]
 sig=signs[:,None,None,None]
 log=-mix_front(x)[2]-np.r_[np.sum(abs(rhs[65:])**2),np.sum(abs(w[65:])**2,axis=(0,2))]/(4*d)
 new=[]
 for j,(take,y) in enumerate(edges):
  if take:
   b,F,H=mix_front(x)
   mu=x+d*b+d*sig*F
   yr=(1-mask)*mu[1:]+innovations[j]+mask*D*x[1:]+lift(w[j+1])
   new.append((True,yr))
   ys=np.concatenate([y,yr])
   u=ys-x-d*b
   c,G,J=mix_front(ys)
   back=x-ys-d*c
   log+=np.minimum(0,H-J+(dot(u,u)-dot(back,back))/(4*d))-dot(mask*(ys-mu),ys-mu)/(4*d)
   x=ys
  else:
   new.append((False,y))
   if score:log+=np.array([radial(x[k:k+1],a/g,y) for k,a in enumerate(signs)])
  if j+1 in frames:
   k=frames.index(j+1)
   assert np.max(abs(x[1:,mask]+w[65+k]/sn-Yread[k]))<1e-10
 return newstart,new,log[1:]-log[0]
def density(start,edges,read):
 a,b,r=bridge(start,edges,read,0.,[g,-g])
 return np.logaddexp(*r)-np.log(2),a,b
out=[]
for batch,(_,fwd,flip,drive) in enumerate(paths):
 X,Z,U,film,S=fwd
 for i in range(4):
  idx=4*batch+i
  y=np.zeros((5,)+mask.shape,complex)
  y[(slice(None),*ix)]=base['y'][idx,::1-2*int(flip[i])]
  y[:, -1, [0,-1,-2],0]=y[:,1,[0,1,2],0].conj()
  read=y[:,mask]
  start=X[i:i+1]
  original=generate(start,Z[:64,i:i+1],U[:64,i],drive[i])
  a,edges,_=bridge(start,original,read,drive[i],[0.],False)
  loga,b,back=density(a,edges,read)
  j=int(drive[i]<0)
  err=max([np.max(abs(b[j]-start[0]))]+[np.max(abs(v[j]-u[0])) for (t,u),(_,v) in zip(original,back) if t])
  assert err<1e-10
  endpoint,_=reverse(a,edges)
  ext=edges+generate(endpoint,Z[64:,i:i+1],U[64:,i],0.)
  final,rv=reverse(a,ext)
  logb,_,_=density(final,rv[:64],read[::-1])
  z=(1-2*int(flip[i]))*(loga-logb)
  out.append([idx,flip[i],drive[i],err,loga,logb,z,np.tanh(z/2)*z])
  print(*out[-1],flush=True)
  np.savetxt(here/'table.txt',out)
  np.savetxt(here/'radial.txt',rows)
