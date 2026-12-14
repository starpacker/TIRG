from pathlib import Path
import sys,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research274'))
from quad import *
from scipy.special import roots_hermitenorm,eval_hermitenorm
S=np.sqrt(.246)
U=1/S
V=freq-12.99/.246
C,D,E=[inv(.002*mask*t) for t in (U*U,U*V,V*V)]
def spec(x):return rfftn(x,axes=axes,norm='forward')
wt=(K[2]>0)+1
def power(a,k):return (wt*abs(spec(a))**2*spec(k).real).sum(axis=axes)
def wk(X,g):
 u=inv(X)
 F=ft(np.sum(inv(1j*ks*X[:,None])**2,axis=1))
 G=freq*X+ft(u**3/6)
 Y=X+h*(g*F-G)
 y=inv(Y);Qy=inv(freq*Y)
 A=inv(ft(y**3+.738*y))
 cs=[];ls=[]
 for j in [2,3,4]:
  c=l=0
  for z,w in zip(*roots_hermitenorm(5)):
   yy=y+S*z
   f=h/12*(Qy+12.99*z/S)*yy**3+h/72*A*yy**3-(yy-u)**3*(yy+u)/24
   c+=f*w*eval_hermitenorm(j,z)/math.factorial(j)/np.sqrt(2*np.pi)
   l+=h/12*yy**3*w*eval_hermitenorm(j-1,z)/math.factorial(j-1)/np.sqrt(2*np.pi)
  cs.append(c);ls.append(l)
 parts=[]
 for j,(c,l) in enumerate(zip(cs,ls),2):
  a,b=spec(c),spec(l)
  p=power(c,C**j)+2*(wt*(a*b.conj()).real*spec(C**(j-1)*D).real).sum(axis=axes)
  p+=power(l,C**(j-1)*E+(j-1)*C**(j-2)*D**2)/j
  parts.append(np.sqrt(np.maximum(0,p*math.factorial(j))))
 m2=[power(a,123*C**(j+1))*math.factorial(j) for j,a in enumerate([3*S*(y*y+.246),3*S*S*y,np.ones_like(y)*S**3],1)]
 rem=sum(3**(j/2)*np.sqrt(v) for j,v in enumerate(m2,1))**2*h/144
 p=red(abs(Y)**2-abs(X)**2)[:,5]/24+s*s
 assert levels[5]==46
 size=np.sqrt(p*p+(4*s*s*red(abs(Y)**2)[:,5]+48*s**4)/24**2)
 err=np.sqrt(sum(a*a for a in parts))+rem
 return np.stack([*parts,rem,size,err,err*size],axis=1)
if __name__=='__main__':
 for g in [0,.02,-.02]:
  a=np.vstack([wk(x,g) for x in np.split(X,16)])
  print(g)
  print(np.quantile(a,[0,.5,1],axis=0),flush=True)
  np.save(Path(__file__).with_name('res'+str(g)+'.npy'),a)
