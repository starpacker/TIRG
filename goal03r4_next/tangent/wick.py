"""Pure three-vertex Fourier moments after removing the zero mode. Diagnostic."""
from prep import *
sys.path.insert(0,str(root/'goal03r3/weakdual/excess'))
import chaos
from functools import lru_cache
from math import factorial,comb,prod
def norm3():
    k=np.stack((j1,j2,j3))
    q=K+1.6
    deg=6-3*((j1==j2)|(j2==j3))
    per=C[:,15]**2/(deg*np.prod(q[k],axis=0))
    per[(k==61).any(0)]=0
    sums=np.bincount(k.ravel(),np.tile(per/3,3))
    m=per.sum()
    print('variance, flat fraction',6*m,np.sqrt(np.max(sums)/m),flush=True)
    return np.sqrt(6*m),int(np.sqrt(np.max(sums)/m)*1000+1)
def make(p):
    @lru_cache(None)
    def value(state):
        if not state:return 1
        def choose(d):
            i=state.index(d)
            fac=p if d<3 else 1000
            return fac*sum(c*value(s)*1000**(len(state)-1-len(s)) for s,c in chaos.matches(state[:i]+state[i+1:],d))
        return min(choose(d) for d in set(state))
    return lambda m:chaos.F(value((3,)*m),1000**m*6**(m//2))
if __name__=='__main__':
    a,p=norm3()
    v=make(p)
    for n in range(2,38,2):
        u=a*float(v(n))**(1/n)
        print('degree, norm, 1e-9 tail',n,u,u*10**(9/n),flush=True)
