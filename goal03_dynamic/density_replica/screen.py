"""Separate, non-inferential high-field screen."""
from core import *
import time
from concurrent.futures import ThreadPoolExecutor
def draw(d,i,tilt,rows=8192):
    z=np.random.default_rng([190265,int(tilt),i]).normal(size=(rows,123))
    o=list(angles())[0][0]
    scale=np.ones(123)
    if tilt:
        scale[0]=2.4;scale[o]=1.4
    l=scale.prod()*np.exp(-.5*((z*z)@(scale**2-1)))
    z*=scale/np.sqrt(q)
    t=d.run(z)
    a,bv=[(a*a).sum(1) for a in np.split(t[:,1:],2,axis=1)]
    return np.c_[t[:,0],a,bv,l,z[:,0],np.linalg.norm(z[:,o],axis=1)]
def report(s):
    lw,x,y,l,v,mx=s.T
    w=np.exp(lw)
    print('count',len(w),'Z',np.mean(w*l),np.mean(w*w*l),'max',w.max(),lw.min())
    for z in (x,y):
        a=z*z
        print('mom',np.mean(l*w*z),np.mean(l*w*a),np.mean(l*w*a*a),np.mean(l*a*a))
        for t in [6,9,12,16,20,25,30,36,40,44,49,52,60,72,81,100]:
            u=z>=t
            if not u.any():break
            print(t,*(f'{r:.4g}'for r in (u.sum(),(l*u).mean(),(l*u*w).mean(),w[u].max(),np.sqrt(np.mean(l*np.maximum(0,a-t*t)**2)))))
        for t in [100,140,180,220,260,310,375]:
            for c in [5,25]:
                b=t*np.logaddexp(0,np.log(c)-lw)
                over=np.maximum(0,a-b)
                gain=t*w*np.expm1(np.minimum(b,a)/t)
                print(t,c,*(f'{r:.4g}'for r in (np.mean(l*gain),np.sqrt(np.mean(l*gain*gain)),sum(over>0),np.mean(l*(over>0)),np.sqrt(np.mean(l*over**2)),gain.max())))
        for i in np.argsort(z)[-3:]:
            print('max',*(f'{r:.3g}'for r in s[i]))
    print(flush=True)
if __name__=='__main__':
    d=Engine()
    with ThreadPoolExecutor(3)as ex:
        for tilt in (False,True):
            z=time.time()
            a=np.vstack(list(ex.map(lambda i:draw(d,i,tilt),range(32))))
            print('seconds',time.time()-z)
            report(a)
    d.clean()
