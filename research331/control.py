from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research330'))
from stein import *
def compute(data,rev):
 z,k,j,mv,target=data
 l,w,g=model(z,k,j,mv,rev)
 c,b,r=gate_deriv(z,k,j,mv)(w)
 a,t=(np.where(mv,j,k),np.where(mv,k,j)) if rev else (k,j)
 sel=j>48 if rev else j<=64
 x,y=z[a[sel]],z[t[sel]]
 u,v=w[a[sel]],w[t[sel]]
 f,F,_=mix_front(x)
 e=y-x-d*f
 DF=2*B(x,u)
 de=v-u+d*(Q*u+fft(ifft(x)**2*ifft(u)/2))
 S0=.01*dot(e,F).sum();D0=1e-7*dot(F,F).sum()
 dS=.01*(dot(de,F)+dot(e,DF)).sum();dD=2e-7*dot(F,DF).sum()
 h=[1.,S0];dh=[0.,dS]
 for n0 in range(2,21):
  dh.append((dS*h[-1]+S0*dh[-1]-2*dD*h[-2]-2*D0*dh[-2])/n0)
  h.append((S0*h[-1]-2*D0*h[-2])/n0)
 raw=np.exp(-D0)*np.cosh(S0)
 assert abs(sum(h[::2])-raw)<1e-10
 rows=[]
 for N0 in (2,4,8,20):
  f=sum(h[o]/(o+1) for o in range(1,N0,2))
  df=sum(dh[o]/(o+1) for o in range(1,N0,2))
  for eps in [1e-5,.001,.01]:
   for power in [1,2]:
    alpha=eps**power/(r**power+eps**power)
    guard=np.prod(1-alpha)
    terms=[raw-1,-guard*l*f,guard*df,guard*f*c,-guard*f*((1+power*alpha)*b).sum()]
    rows.append(terms)
 return np.array(rows).reshape(4,3,2,5)
results=[]
for path in paths:
 dat=collect(path)
 for i in range(4):
  data=chain(dat,i)
  A=(compute(data,0)-compute(data,1))/2
  assert abs(A[...,0]-data[-1]).max()<1e-10
  results.append(A)
out=np.array(results)
np.save(root/'research331/data.npy',out)
print(np.mean(out.sum(-1)**2,axis=0)**.5)
print('components',np.mean(out[:,-1,0,1]**2,0)**.5)
