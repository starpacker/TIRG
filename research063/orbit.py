# Discrete conditional orbit average, keeping passive MH acceptance in the measure.
from pathlib import Path
src=(Path(__file__).resolve().parents[1]/'research062/flow.py').read_text()
exec(src.split('rows=[]')[0])
from itertools import product
def rotate(x):
 y=np.repeat(x,len(phases),axis=0)
 for i in range(3):
  y[:,1,i,0]*=np.tile(phases[:,i],len(x))
  y[:,-1,-i,0]=y[:,1,i,0].conj()
 return y
def integrate(X,Y):
 x=rotate(X);y=rotate(Y)
 f,F,H=mix_front(x)
 r,R,J=mix_front(y)
 U=-H-dot(y-x-d*f,y-x-d*f)/(4*d)
 V=-J-dot(x-y-d*r,x-y-d*r)/(4*d)
 w=np.minimum(U,V)
 def pack(v):return v.reshape(len(X),-1)
 norm=pack(U)
 weights=np.exp(pack(w)-np.logaddexp.reduce(norm,axis=1)[:,None])
 t,L=odds(x,y,f,F)
 u,B=odds(y,x,r,R)
 p=trial(x);q0=trial(y)
 a,b=factors(x);c,e=factors(y)
 geom=((a[:,:16]*e[:,15::-1]-c[:,:16]*b[:,15::-1]).real.sum(1))/4
 diff=np.exp(-L)*(np.cosh(t)+p*np.sinh(t))-np.exp(-B)*(np.cosh(u)+q0*np.sinh(u))
 assert abs(pack(geom).mean(1)).max()<1e-13
 return np.stack([(weights*pack(geom*row)).sum(1) for row in diff],1)
rows=[]
phases=np.exp(2j*np.pi*np.array(list(product(range(2),range(4),range(2))))/[2,4,2])
for k,(X,Z,U,film,S) in enumerate(z['paths']):
 for n in range(64):
  f,F,H=mix_front(X)
  y=X+d*f+np.sqrt(2*d)*Z[n]
  r,R,J=mix_front(y)
  A=H-J+(dot(y-X-d*f,y-X-d*f)-dot(X-y-d*r,X-y-d*r))/(4*d)
  mat=integrate(X,y)
  for i in range(4):rows.append([4*k+i,n,*mat[i]])
  X=np.where((U[n]<np.minimum(0,A))[:,None,None,None],y,X)
v=np.array(rows)
np.savetxt(here/'orbit.csv',v,delimiter=',')
ref=np.loadtxt(root/'research062/edge.csv',delimiter=',')
assert np.all(ref[:,:2]==v[:,:2])
print('mean',v[:,2:].mean(0))
print('rms',np.sqrt((v[:,2:]**2).mean(0)))
print('ratio',np.sqrt((v[:,2:]**2).sum(0)/(ref[:,-3:]**2).sum(0)))
