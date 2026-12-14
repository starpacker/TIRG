from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'research143'))
from run import *
here=Path(__file__).resolve().parent
def seam(x,e):
 total=[]
 for ok,y in e:
  if not ok:
   total.append(radial(x,0.,y))
   continue
  b,F,H=mix_front(x)
  c,G,J=mix_front(y)
  u=y-x-d*b
  back=x-y-d*c
  total.append(min(-dot(u,u)[0]/(4*d),H[0]-J[0]-dot(back,back)[0]/(4*d)))
  break
 return sum(total)
def inspect(a,e,Y):
 z,steps,r=bridge(a,e[:64],Y,0.,[g,-g])
 x=reverse(a,e[:64])[0]
 u=reverse(z,steps)[0]
 l=seam(x,e[64:])
 delta=np.array([seam(q[None],e[64:])-l for q in u])
 raw=np.logaddexp(*r)-np.log(2)
 corr=np.logaddexp(*(r+delta))-np.log(2)
 return [raw,corr,*delta,np.sqrt(dot(u-x,u-x)).max()]
data=[]
for i in range(8):
 with np.load(here.parent/f'research143/path{i}.npz') as file:
  a=file['x'];edges=list(zip(file['flags'],file['items'][:,None]));Y=file['read']
 x,e=reverse(a,edges)
 l=inspect(a,edges,Y)
 r=inspect(x,e,Y[::-1])
 data.append([i,*l,*r])
 print(i,l[0]-r[0],l[1]-r[1],l[-1],r[-1],flush=True)
 np.savetxt(here/'seam.txt',data)
