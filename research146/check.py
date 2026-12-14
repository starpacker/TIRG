from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
def calc(i):
 a=np.loadtxt(here/f'grid{i}.txt')
 t,w,r,h,b=a[1:,:5].T
 s=r+np.log(w)
 z=logsumexp(s+h)-logsumexp(s+b)
 u=s+np.logaddexp(h,b)
 u=np.exp(u-logsumexp(u))
 before=u@((h-b)*np.tanh((h-b)/2))
 after=z*np.tanh(z/2)
 assert before+1e-14>=after
 return [a[0,3]-a[0,4],z,before,after]
if __name__=='__main__':
 x=np.array([calc(i) for i in range(8)])
 print(x)
 print('means',x.mean(0))
