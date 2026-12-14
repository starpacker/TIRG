from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
def logdensity(i,k,stride):
 u,r,l,m,s=np.loadtxt(here/f'film{i}_{k}.txt',ndmin=2).T
 j=np.argmin(abs(u-s))
 idx=(np.arange(len(u))-j)%stride==0
 p=np.logaddexp(l,-l)-np.log(2)-m
 return logsumexp((r+p)[idx])-logsumexp(r[idx])
def inspect(i):
 p,q=[logdensity(i,k,32) for k in range(2)]
 out=[]
 for h in (32,4,2,1):
  a,b=[logdensity(i,k,h) for k in range(2)]
  value=(np.exp(a)-np.exp(b))*(a-b)/(np.exp(p)+np.exp(q))
  out.append(value)
 return out
v=np.array([inspect(i) for i in range(8)])
print(v)
print(v.mean(0))
