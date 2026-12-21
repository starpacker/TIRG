"""Screen conditional on 122 components, numeric integration over scalar zero mode."""
from deriv import *
from concurrent.futures import ThreadPoolExecutor
import time
def make(d,k1,N=4096):
    x=np.random.default_rng([88843212,k1]).normal(size=(N,123))/np.sqrt(q)
    x[:,0]=0.
    z=d.run(x)
    x[:,0]=1.
    y=d.run(x,threshold=1e9)
    x[:,0]=-1.
    t=d.run(x,threshold=1e9)
    return np.c_[z,(y[:,:13]-t[:,:13])/2,(y[:,:13]+t[:,:13])/2-z[:,:13]]
def evalz(a,v,g,c):
    # coefficients assume no stabilization (always negligible on pilot)
    w=a[:,0]+v*(a[:,18]+b/6+v*(a[:,31]+1/24+v*(-b/6-v/24)))
    j,m=1+6*c,7+6*c
    vals=a[:,j:m]+v*(a[:,18+j:18+m]+v*a[:,31+j:31+m])
    y=np.linalg.norm(vals,axis=1)
    return w,y
def screen(a,t=270,C=40):
    dr=np.array([0,.1,.2,.35,.5,.75,1,1.25,1.5,2.,2.5,3.,3.5,4.])
    for c in [0,1]:
        f=np.zeros((len(a),len(dr)))
        for v in np.arange(-6,6,.1)+.05:
            w,z=evalz(a,v,0,c)
            # For diagnostic only. Jet only at 0.
            gauss=np.exp(-.5*m*v*v)*.1*np.sqrt(m/(2*np.pi))
            J=a[:,13+c]+.45*abs(v)+.145*v*v
            H=a[:,15+c]+.105*abs(v)
            G=a[:,17]+.4*abs(v)+.14*v*v
            for i,r in enumerate(dr):
                M=t*np.logaddexp(0,np.log(C)-w-r*G-.334*r*r)
                f[:,i]+=gauss*np.maximum(0,(z+r*(J+r*(H+.025*r)))**4-M)**2
        from math import erfc,sqrt
        fee=0.
        for i,r in enumerate(dr):
            Q=f[:,i]
            fee+=.5*erfc((5+(dr[i-1] if i else 0))/sqrt(2))*Q.max()
            print(c,r,*(f'{t:.4g}'for t in (Q.max(),Q.mean(),np.quantile(Q,.999),fee)),flush=True)
        i=np.argmax(f[:,0])
        print(a[i])
if __name__=='__main__':
    d=Deriv()
    with ThreadPoolExecutor(4)as e:
        start=time.time()
        a=np.vstack(list(e.map(lambda k:make(d,k),range(24))))
        print('time',time.time()-start,flush=True)
        screen(a)
    d.clean()
