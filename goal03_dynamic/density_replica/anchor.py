from deriv import *
from concurrent.futures import ThreadPoolExecutor
import time
def draw(d,i,tilt,rows=4096):
    z=np.random.default_rng([1823649,int(tilt),i]).normal(size=(rows,123))
    o=list(angles())[0][0]
    scale=np.ones(123)
    if tilt:
        scale[0]=2.4;scale[o]=1.4
    z*=scale
    y0=z[:,0]
    vis=np.linalg.norm(z[:,o],axis=1)
    l=scale.prod()*np.exp(-.5*((z*z)@(1-1/scale**2)))
    t=d.run(z/np.sqrt(q))
    a,bv=[np.linalg.norm(a,axis=1)for a in np.split(t[:,1:13],2,axis=1)]
    return np.c_[t[:,0],a,bv,l,y0,vis,t[:,13:]]
def report(s):
    w,x,y,l,v,r,j,k,h,m,g=s.T
    print('count',len(w),'max',s.max(axis=0),flush=True)
    for z,J,H in [(x,j,h),(y,k,m)]:
        for i in np.argsort(z)[-3:]:print('max',*(f'{r:.3g}'for r in s[i]))
        for t in [200,270,340]:
            for c in [40]:
                b=t*np.logaddexp(0,np.log(c)-w)
                over=np.maximum(0,z**4-b)
                a=l*over**2
                print(t,c,*(f'{r:.4g}'for r in ((l*(over>0)).mean(),np.sqrt(a.mean()),np.sqrt(np.minimum(a,3000).mean()),np.sqrt(np.mean(a*a)),a.max())))
                if np.max(a)>0:print('high',s[np.argmax(a)])
                if t!=270:continue
                for dr in [0,.25,.5,.75,1,1.25,1.5,1.75,2,2.5,3,4]:
                    B=t*np.logaddexp(0,np.log(c)-w-dr*g-.334*dr**2)
                    u=np.maximum(0,(z+dr*(J+dr*(H+.025*dr)))**4-B)
                    # lower envelope of the likelihood ratio
                    a0=np.sqrt(.5*(1-1/2.4**2))
                    av=np.sqrt(.5*(1-1/1.4**2))
                    rho=np.maximum(0,np.sqrt((a0*v)**2+(av*r)**2)-a0*dr)
                    rat=np.exp(rho**2)/(2.4*1.4**6)
                    v2=np.maximum(0,u*u-3000*rat)
                    print(dr,np.sum(l*(v2>0))/len(s),*(f'{t:.4g}'for t in (v2.max(),np.mean(l*v2),np.mean(l*u*u),u.max())),flush=True)
if __name__=='__main__':
    d=Deriv()
    with ThreadPoolExecutor(3)as ex:
        for tilt in (False,True):
            z=time.time()
            a=np.vstack(list(ex.map(lambda i:draw(d,i,tilt),range(40))))
            print('seconds',time.time()-z)
            report(a)
    d.clean()
