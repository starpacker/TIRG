from pathlib import Path
here=Path(__file__).resolve().parent
old=here.parent/'research035'
src=(old/'center.py').read_text().split('exec(source)')[0]
exec(src.replace("Path(__file__).with_name('run.py')","(old/'run.py')"))
code="""
from parity_reference import mask,n
from scipy.fft import rfftn,irfftn
from math import factorial
axes=(-3,-2,-1)
def ft(x):return rfftn(x,axes=axes,norm='forward')
def covariances():
 U=1/np.sqrt(.246)
 V=freq-12.99/.246
 return [ifft(.002*mask*t) for t in (U*U,U*V,V*V)]
C,D,E=covariances()
def conv(k):return ft(k).real
kernels=[]
for j in (1,2,3):
 kernels.append(tuple(map(conv,[factorial(j)*C**j,factorial(j)*C**(j-1)*D,
   factorial(j-1)*(C**(j-1)*E+(j-1)*C**max(0,j-2)*D**2)])))
def variance(c,l):
 out=[]
 weights=np.ones_like(freq)*2
 weights[...,0]=1
 if n%2==0:weights[...,-1]=1
 for j,(u,v,w) in enumerate(kernels):
  a=ft(c[j]);b=ft(l[j])
  out.append(np.sum(weights*(u*abs(a)**2+2*v*(a*b.conj()).real+w*abs(b)**2),axis=axes))
 return np.array(out)
"""
source=source.replace('def avg',code+'\ndef avg').replace(' mean=g2=', ' c=[0]*3;l=[0]*3\n mean=g2=').replace('  mean+=','''  H=[1,node,node**2-1,node**3-3*node]
  for j in (1,2,3):
   c[j-1]+=wt/np.sqrt(2*np.pi)*local*H[j]/factorial(j)
   l[j-1]-=wt/np.sqrt(2*np.pi)*d/2*p*H[j-1]/factorial(j-1)
  mean+=''').replace(' non=d',''' parts=variance(c,l)
 assert np.min(parts)>-1e-16 and np.all(parts.sum(0)<=var+1e-16)
 var=parts.sum(0)
 non=d''').replace('mean,var,non','mean,*parts,var,non').replace('Mean,varUpper','Mean,V1,V2,V3,var').replace("'center.csv'","'wick.csv'")
exec(source)
