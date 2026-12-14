from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research280'))
from center import *
p=np.array([i for i in np.ndindex(*q.shape) if mask[i] and (i[2]>0 or 0<i[1]<=3 or (i[1]==0 and 0<i[0]<=3))])
assert len(p)==61
ind=tuple(p.T)
def real(z):
 y=z[(slice(None),)+ind]
 return np.column_stack([z[:,0,0,0].real,y.real*np.sqrt(2),y.imag*np.sqrt(2)])
I=np.eye(123)
def synth():
 Z=np.zeros((123,*q.shape),complex)
 Z[:,0,0,0]=I[:,0]
 for j,(a,b,c) in enumerate(p):
  Z[:,a,b,c]=(I[:,j+1]+1j*I[:,j+62])/np.sqrt(2)
  if not c:Z[:,-a,-b,c]=Z[:,a,b,c].conj()
 return inv(Z).reshape(123,-1)
mat=synth()
Q=np.r_[1,q[ind],q[ind]]
H=Q==46
assert H.sum()==24 and abs(real(X)@mat-inv(X).reshape(len(X),-1)).max()<1e-12
Umat=mat/np.sqrt(123)
Vmat=mat*(s*(Q-12.99/.246))[:,None]
ss=(root/'research274/quad.py').read_text()
exec(ss[ss.index('def model'):ss.index(' R=red(abs(L)')].replace('def model(X,g,N):','def lin(X,g=0):')+' return mu,real(L)\n')
def solve(X,N):
 cs,ls,Y,F,parts,m2=wk(X,0)
 mu,L=lin(X)
 c,l=[a[0].reshape(len(X),-1) for a in [cs,ls]]
 ngrid=mat.shape[1]
 R=(Umat*c[:,None,:])@Umat.T/ngrid
 J=(Umat*l[:,None,:])@Vmat.T/ngrid
 R=R+(J+J.transpose(0,2,1))/2
 assert np.max(abs(np.sqrt(2*(R*R).sum(axis=(1,2)))-parts[0]))<1e-14
 M=R+np.diag(.5*h*h*Q**2)
 lam,B=np.linalg.eigh(M)
 t,w=np.polynomial.legendre.leggauss(N)
 t=105*(1+t)
 w=105*w/(np.pi*(.25+t*t))
 z=.5+1j*t[:,None]
 out=[]
 for j in range(len(X)):
  a=lam[j]
  W=B[j]
  d=1+2*z*a
  l=L[j]@W
  r=h*.02*real(F)[j]@W/s
  base=real(Y)[j,H]
  x=(real(X)[j,H]**2).sum()
  def value(k):
   u=l+2*k*r*a
   A=np.exp(-z[:,0]*(mu[j]+k*(l@r)+k*k*(a@(r*r))-a.sum())-.5*np.log(d).sum(1)+.5*((z*z/d)@(u*u)))
   m=base+s*((k*r-z*u/d)@W[H].T)
   inc=((m*m).sum(1)-x+s*s*((1/d)@(W[H]**2).sum(0)))/24
   return w@A.real,w@(A*inc).real
  out.append([a.min(),a.max(),*value(0),*value(1),*value(-1)])
 return np.array(out)
if __name__=='__main__':
 data=np.vstack([solve(x,192) for x in np.split(X,32)])
 np.save(root/'research281/result.npy',data)
 print('check',abs(data[:8]-solve(X[:8],384)).max(0))
 v=np.load(root/'research280/v.npy')
 O,we,*_=np.load(root/'research279/46.npy')
 y=data[:,[5,7]].mean(1)-data[:,3]-v[1:3].sum(0)/2
 cost=we*(np.linalg.norm(v[7:9],axis=0)/2+v[9])
 print(data.min(0)[:2],data.max(0)[:2])
 for a in [y,cost,y-cost]:
  print(a.mean(),np.quantile(a,[.1,.5,.9]))
 print(np.sum(y>cost),np.sum(y< -cost))
