from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research282'))
from linear import *
kernel=inv(mask.astype(float))
cross=2*h*inv(1j*ks*mask)
conv=ft(kernel*cross)
j0=avg(kernel*(cross**2).sum(0))
def grad(X,Y,F):
 G=q*X+ft(inv(X)**3/6)
 m=inv(Y)
 D=inv(1j*ks*Y[:,None])
 fb=ft((D**2).sum(1))
 fb[:,0,0,0]+=2*h*((q-1)*n).sum()
 L=G+(q+.123)*Y+ft(m**3/6)
 V=2*D*inv(L)[:,None]+inv(conv*ft(m*m+.246)[:,None])
 d=-(1j*ks*ft(V)).sum(1)+(q+.123)*fb+ft(m*m*inv(fb)/2)
 d+=ft(2*m*inv((conv.conj()*ft(D)).sum(1)))
 d[:,0,0,0]+=j0
 return .01*s*real(h*d-fb-F)
code=src[:src.index(' out=[]')]+"""
 v=grad(X,Y,F)
 out=[]
 for j in range(len(X)):
  a=lam[j]
  d=1+2*z*a
  l=L[j]@B[j]
  A=np.exp(-z[:,0]*(mu[j]-a.sum())-.5*np.log(d).sum(1)+.5*((z*z/d)@(l*l)))
  J=(-(w*A)@(z/d)).real*l
  out.append([w@A.real,J@(v[j]@B[j]),J@(-2*h*.02*real(F)[j]@B[j]/s),np.linalg.norm(J)])
 return np.array(out)
"""
exec(code)
data=np.vstack([solve(x,192) for x in np.split(X,32)])
print(abs(data[:4]-solve(X[:4],384)).max(0))
np.save(root/'research291/data.npy',data)
r=np.load(root/'research289/source.npy')[:,:3].sum(1)*1e-5
a,b,c,j=data.T
print(a.mean(),j.mean())
for d in [a*r,b,c,b-c,a*r+b,(a-a.mean())*r+b]:
 print(np.mean(d*d)**.5,np.mean(d**4)**.25,np.corrcoef(r,d)[0,1])
