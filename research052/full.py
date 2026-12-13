from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research051'))
from gpu import *
from quick import screen
from cupyx.scipy.special import ndtr
axes=(-3,-2,-1)
def mx(u):return cp.max(u,axis=axes)
def nm(u):return cp.sqrt(avg(u*u))
def branch(X,F,s,dummy):
 size=len(X)
 a0=.073*(1+host.cos(host.pi*(host.arange(5)+.5)/5))
 a=cp.tile(cp.asarray(a0),size)
 b=a+.001*(2.28-2.68*a)
 x=cp.repeat(X,5,axis=0)
 x[:,0,0,0]+=s*a
 g=freq*x+fft(inv(x)**3/6)
 w=-g+s*.02*cp.repeat(F,5,axis=0)
 if dummy:
  x=cp.repeat(X,5,axis=0)
  g=freq*x+fft(inv(x)**3/6)
  w[:,0,0,0]-=s*(b-a)/d
 m=x+d*w
 u=inv(x);y=inv(m);r=y-u
 G=(freq+.123)*m+fft(y**3/6)
 val=inv(G)
 mu=.2042355+d/4*(avg(val**2-inv(g)**2)+12.99*(avg(y*y)+.246))
 mu-=(avg(r**3*(y+u)+1.476*r*y)+3*.246**2)/24
 L=d/2*((freq+.123)*G+fft(y*y*val/2)+12.99*m)
 L-=fft((3*r*r*(y+u)+r**3+1.476*(r+y))/24)
 V=cp.stack([mu,2*d*avg(inv(L)**2)],1).reshape(size,5,2)
 trans=cp.asarray(host.linalg.inv(host.polynomial.chebyshev.chebvander(a0/.073-1,4)))
 co=(trans[None,:,:,None]*V[:,None]).sum(2)
 center=co[:,0]
 radius=abs(co[:,1:]).sum(1)+tail(X,F)+1e-11
 return center-radius,center+radius
src=(root/'research047/fast.py').read_text().split('code="""')[1].split('"""')[0]
exec(src.replace('np.max(abs(x))','mx(abs(x))').replace('np.array([mu,.002*grad**2])','cp.stack([mu,.002*grad**2],1)'))
src=(root/'research048/run.py').read_text()
src='def mass('+src.split('def mass(')[1].split('for i,j,x in rows:')[0]
extra=(root/'research048/direct.py').read_text().split('code="""')[1].split('"""')[0]
src=src.replace(' B=sd*sd',extra+' B=sd*sd').replace('ft(','fft(').replace('[0,0,0]','[:,0,0,0]').replace('lo[','lo[:,').replace('hi[','hi[:,').replace('np.max(v2(y))','mx(v2(y))')
for z in 'yqrx':src=src.replace(z+'.max()', 'mx('+z+')')
src=src.replace('c2=-rem if t>=0 else rem+.002*d/4*82**2','c2=cp.where(t>=0,-rem,rem+.002*d/4*82**2)').replace('max(0,p*','cp.maximum(0,p*').replace('P=max(','P=maximum(').replace('max(m*m,','cp.maximum(m*m,').replace('np.sqrt(lo[:,1])','np.sqrt(cp.maximum(lo[:,1],1e-30))')
def maximum(*args):
 z=args[0]
 for a in args[1:]:z=cp.maximum(z,a)
 return z
exec(src)
def masses(X,F):
 ans=[]
 for s in [-1,1]:
  for dummy in [0,1]:
   lo,hi=branch(X,F,s,dummy)
   q=mass(X,F,s,dummy,lo,hi)[-1]
   ans.append(cp.where(lo[:,1]>0,q,0))
 return cp.stack(ans,axis=1)
if __name__=='__main__':
 X=cp.asarray(host.load(root/'research051/dev.npy'))
 ref=host.loadtxt(root/'research048/direct.csv',delimiter=',')[:,-1].reshape(-1,4)
 for j in range(2):
  t=time.time()
  v=cp.asnumpy(cp.concatenate([masses(x,fft((inv(1j*ks*x[:,None])**2).sum(1))) for x in cp.split(X,16)]))
  print(time.time()-t,abs(v-ref).max(),v.min(),flush=True)
  assert abs(v-ref).max()<1e-9
