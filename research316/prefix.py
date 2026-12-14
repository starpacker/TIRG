from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research020/reflect.py').read_text().split('for group,')[0]
exec(src)
def edge(x,y,e):
 f,F,H=mix_front(x)
 h,G,J=mix_front(y)
 r=x-y-d*h
 A=np.exp(np.minimum(0,H-J+(dot(e,e)-dot(r,r))/(4*d)))
 def w(u,v):return np.exp(.01*dot(u,v)[:,None]*sign-1e-7*dot(v,v)[:,None])
 return A[:,None],w(e,F),w(r,G),r
def collect(path):
 x,Z,U,film,S=path
 states=[x];fwd=[];rev=[];edges=[]
 for j in range(N):
  e=np.sqrt(2*d)*Z[j]
  y=x+d*mix_front(x)[0]+e
  A,w,v,r=edge(x,y,e)
  ok=(U[j]<np.log(A[:,0]))[:,None]
  z=np.where(ok[:,:,None,None],y,x)
  fwd.append(w);rev.append(np.where(ok,v,w))
  edges.append((e,np.where(ok[:,:,None,None],r,e)))
  x=z;states.append(x)
 return states,np.array(fwd),np.array(rev),edges
def calc(data,reverse,trial):
 X,W,V,E=data
 if reverse:X=X[::-1];W=V[::-1];E=E[::-1]
 val=W[:T].prod(0)
 raw=val.copy()
 suffix=W[B:T].prod(0)
 def rho(i,x):
  a=trial*.02*115*(1-np.exp(-2.6*i*d))
  return 1+(x[:,0,0,0].real[:,None]*sign)*a
 total=rho(B,X[B])*suffix
 for i in range(B-1,-1,-1):
  z=X[i+1];e=E[i][0 if reverse else 1]
  m=z+d*mix_front(z)[0]
  out=[]
  for innov in [e,-e]:
   y=m+innov
   A,w,v,_=edge(z,y,innov)
   out.append(A*(v*rho(i,y)-w*rho(i,z)))
  total+=suffix*(rho(i,z)-rho(i+1,z)+sum(out)/2)
  suffix*=W[i]
 assert abs(suffix-val).max()<1e-10
 return raw.mean(1),total.mean(1)
res=[]
for p in paths:
 dat=collect(p)
 for i in [0,1]:
  a,b=calc(dat,i,0)
  c=np.exp(-g*g*np.array(p[4])[2*i+1]/2)*np.cosh(g*np.array(p[4])[2*i])
  print(i,d,g,B,T,N,a,c); assert abs(a-c).max()<1e-9
  res.append([a,b,calc(dat,i,1)[1]])
A=np.array(res).reshape(2,2,3,4).transpose(2,1,0,3).reshape(3,2,8)
diff=(A[:,0]-A[:,1])/2
print('scores',diff)
print('rms',np.mean(diff**2,1)**.5)
np.save(Path(__file__).with_name('weights.npy'),A)
