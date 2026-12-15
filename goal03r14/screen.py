"""Local matrix comparison. Linearized screen only, no quadratic noise term here."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'goal03r13'))
from shell import *
S=rates.sum(1)**2-rates@Q
def cost14(w,l,d,f=1.):
 C=1+k*(float(c)-float(h)/d)
 C[0]=1-float(h)*d
 M=C*l-w
 if min(M)<=0:return 1e5+1e4*abs(min(M))
 return z@w+l*float(E)+(l*float(e0)+2*w[0]*float(b))**2/(4*M[0])+((l*float(e1)+2*w)**2*variance/(M+f*l*Q)).sum()/4+l*l*(wt/(rates@M+f*l*S)).sum()/4
def propose14(w,f=1.):
 x=np.array([float(t) for t in w])
 norm=x.sum();x/=norm
 l=3*max(x[0],max(x[1:]/k[1:]))+.15
 res=minimize(lambda a:cost14(x,*a,f),[l,1.55],method='Nelder-Mead',bounds=[(.00001,100),(.6,3.78)],options=dict(xatol=1e-9))
 return res.fun*norm,res.x[0]*norm,res.x[1]
if __name__=='__main__':
 for w in [np.ones(9),np.eye(9)[0],np.eye(9)[2]/12, np.eye(9)[5]/24]:
  for f in [0.,.5,1.,2.,4.]:
   print(w.argmax(),f,propose14(w,f))
