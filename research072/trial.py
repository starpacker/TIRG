from pathlib import Path
import numpy as np,sys
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
def trial(i,h=.03,R=3.6):
 p=dict(np.load(here/('movie%d.npz'%i)))
 x=np.arange(-round(R/h),round(R/h)+1)*h
 d=round(.48/h)
 y=np.arange(len(x))[:,None]+np.arange(-d,d+1)
 ok=(y>=0)&(y<len(x))
 y=y.clip(0,len(x)-1)
 c=np.polynomial.polynomial.polyval
 W=h*np.broadcast_to(np.exp(-c(x,p['H'][0])+p['H'][0,0]),(4,len(x))).copy()
 offset=-p['H'][0,0]+p['L'][:,0,0].sum()
 for j,take in enumerate(p['take']):
  I,J=(y,np.arange(len(x))[:,None]) if take else (np.arange(len(x))[:,None],y)
  def ev(z):
   return c(x,z[:,0])[I]+c(x,np.r_[0,z[0,1:]])[J]+c(x,np.r_[0,z[1:,1]])[I]*x[J]+x[I]*c(x,np.r_[0,0,z[1,2:]])[J]
  A=np.minimum(0,ev(p['A'][j]))
  base=ok*np.exp(ev(p['L'][j])-p['L'][j,0,0])*h*16*(np.exp(A) if take else -np.expm1(A))
  for rev in range(2):
   active=j>=48 if rev else j<64
   u=int(rev and take)
   if active:
    score=ev(p['T' if u else 'S'][j])
    cost=p['V'][j,u]
   for k in range(2*rev,2*rev+2):
    mat=base*np.exp((1-2*(k%2))*score-cost) if active else base
    W[k]=(mat*W[k,y]).sum(1) if take else W[k]*mat.sum(1)
 with np.errstate(divide='ignore'):return offset+np.log(W.sum(1))
if __name__=='__main__':
 for i in map(int,sys.argv[1:]):
  for j in range(16):print(i,j,*trial(16*i+j),flush=True)
