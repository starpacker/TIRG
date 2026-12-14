from pathlib import Path
import sys,json,time
here=Path(__file__).resolve().parent
base=here.parent/'research053'
exec((base/'run.py').read_text().split('def main')[0])
from full import fft,ks,freq,avg
from itertools import product
ks0=[u for u in product(range(-3,4),repeat=3) if sum(x*x for x in u)<=9]
from collections import Counter
count=Counter(tuple(a+b for a,b in zip(i,j)) for i in ks0 for j in ks0)
lam=max(sum(count[tuple(a-b for a,b in zip(i,j))] for j in ks0) for i in ks0)
print('triple',lam,flush=True)
def calc(X):
 x=inv(X)
 f=inv(fft((inv(1j*ks*X[:,None])**2).sum(1)))
 g=freq*X+fft(x**3/6)
 a=(123*x-inv(freq*g+fft(x*x*inv(g)/2)))/2
 norm=cp.sqrt(avg(a*a))
 e=a/norm[:,None,None,None]
 c=avg(f*e)
 r=f-e*c[:,None,None,None]
 F2=avg(f*f)
 h=avg(x*e**3)
 A=avg((x*e)**2)
 B0=lam*avg(x*x)/3+123*A/2
 B1=246*A+5*h*h/18
 err=(cp.sqrt(B0)+cp.sqrt(B1))**2/norm
 lead=4*c*c*norm
 cross=2*c*c*h+4*c*avg(x*e*e*r)+4*avg(x*e*r*r)
 return cp.asnumpy(cp.stack([lead,cross,F2*err,norm,err,F2,avg(x*x)],1))
if __name__=='__main__':
 rows=[]
 for j in range(96):
  old=np.load(base/f'block{j:03}.npz')
  g=np.random.default_rng(0)
  g.bit_generator.state=json.loads(old['before'].item())[0]
  ids=old['ids']
  for pos in range(0,int(old['total']),256):
   x=draw(g,256)
   ix=ids[(ids>=pos)&(ids<pos+256)]-pos
   if len(ix):rows.append(calc(cp.asarray(x[ix])))
  assert g.bit_generator.state==json.loads(old['after'].item())[0]
  if j%10==0:print(j,np.concatenate(rows).mean(0),flush=True)
 z=np.concatenate(rows)
 np.save(here/'moments.npy',z)
 print(z.mean(0),z.max(0))
