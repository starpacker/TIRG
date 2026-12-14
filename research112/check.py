from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
src=(here.parent/'research103/check.py').read_text()
exec(src[:src.index('def density')])
def K(t):return t*np.tanh(t/2)
def calc(i):
 r,p,q=np.loadtxt(here/f'film{i}.txt').T
 w=r+np.logaddexp(p,q);w=np.exp(w-logsumexp(w))
 t=logsumexp(r+p)-logsumexp(r+q)
 assert abs(p-q).max()<28
 upper=K(t)
 before=w@K(p-q)
 assert upper<before+1e-12
 u=1e-5*f[i]
 lo=2*u*np.arctanh(u)+(2*np.arctanh(u)+2*u/(1-u*u))*(np.tanh(t/2)-u)
 return [1/(w@w),K(p[0]-q[0]),before,upper,lo]
v=np.array([calc(i) for i in range(8)])
print(v)
print('means',v.mean(0))
