import numpy as np
from pathlib import Path
from scipy.integrate import quad
from scipy.special import ndtr
here=Path(__file__).resolve().parent
def data(k,f):return np.loadtxt(here.parent/('research%03d'%k)/(f+'.csv'),delimiter=',')
p=data(43,'threshold')
v=data(37,'residual')
w=data(39,'rows')
c=data(40,'cost')
assert np.all(p[:,-1]>p[:,9])
out=[]
for j,a in enumerate(v):
 i,n,s=a[:3]
 r,l=p[(p[:,0]==i)&(p[:,1]==n)&(p[:,2]==s),-1]
 z=min(r,l)
 M=a[-4]
 t=w[j,3]
 T=c[j,3]
 chi=np.sqrt(np.expm1(t*t))
 K=.5*M*M+(z+M)*np.log1p(M/z)-M
 D=K+chi*M+T*np.log1p(M/z)
 V=M*M*(np.exp(2*np.sqrt(5)*t)+(1+min(T/l,chi/np.sqrt(l)))/z)
 shift=.00228*(1-(1-.00268)**0)
 # offset recorded by pilot
 A=np.load(here.parent/'research032'/('base%d.npz'%i))['a'][int(n)]
 X=p[(p[:,0]==i)&(p[:,1]==n)&(p[:,2]==0),4].item()
 h=K+np.sqrt((np.expm1(t*t)-t*t+.001*A**4*X/8)*V)
 out.append([i,n,s,K,D,V,h])
out=np.array(out)
np.savetxt(here/'cost.csv',out,delimiter=',')
for i in range(8):print(i,out[out[:,0]==i,3:].sum(axis=0)/2)
# Check threshold formula for each Hermite polynomial separately
for t in np.linspace(-2,2,9):
 for j in range(5):
  def H(x,k):return np.polynomial.hermite_e.hermeval(x,[0]*k+[1])
  actual=quad(lambda z:H(z,j)*np.exp(-z*z/2)/np.sqrt(2*np.pi),t,np.inf,epsabs=1e-13)[0]
  expected=ndtr(-t) if not j else np.exp(-t*t/2)/np.sqrt(2*np.pi)*H(t,j-1)
  assert abs(actual-expected)<1e-11
