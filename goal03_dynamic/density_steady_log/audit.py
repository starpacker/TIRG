"""Analytic polynomial through five fixed zero-modes versus the C coefficients."""
from terms import root, F, R
import direct
from tables import np,space,core,q,json,sys
import ctypes as ct
def exact(z):
    # Reconstruct the original physical expression, from five values without phi.
    m=np.array([-2.,-1.,0.,1.,2.])
    X=np.repeat(z,5,axis=0)
    t=np.tile(m,len(z))
    X[:,0]=t-.824
    w,g=direct.oracle(X,0)
    ex=np.maximum(0,np.sqrt(.025*t**2+np.sum(X[:,1:]**2,axis=1))-3.5)
    poly=(w[:,0]+10.25*(ex**3/3+1.75*ex**2)).reshape(-1,5)
    return np.linalg.solve(np.vander(m,5,increasing=True),poly.T).T
def run():
    d,clean=space.gcc(root/'test.c')
    d.test_log.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_int,ct.c_void_p]
    d.test_log.restype=None
    try:
        z=direct.probes().copy()
        z[:,0]=100
        g=np.ones_like(z[0]);g[0]=0
        p=core.table(0)
        def coeff(x,r,sign):
            a=np.empty(20)
            d.test_log(p,x.ctypes.data,r,sign,a.ctypes.data)
            assert np.isfinite(a).all()
            return a
        centers=exact(z)
        e0=max(np.max(np.abs(coeff(x,0,1)[:5]-c))for x,c in zip(z,centers))
        assert e0<1.e-8
        print('centre check',len(z),e0,flush=True)
        a=[];Z=[]
        for i,x in enumerate(z):
            for r in [.001,.35,2.,8.5]:
                u=np.zeros(123)
                if i%3==0:u[1]=1.
                elif i%3==1:u[1:]=np.sin((.8+r)*np.arange(122))
                else:u[1:]=x[1:]+.003
                y=x+u/np.linalg.norm(u)/np.sqrt(np.array(q,float))*r
                Z.append(y)
                a.append([coeff(x,r,s)[5:10]for s in [-1,1]])
        c=exact(np.array(Z))
        shift=c[:,None,:]*np.array([[1,-1,1,-1,1],[1,1,1,1,1]])
        gap=(np.asarray(a)-shift).min(axis=(0,1))
        print('shifts, raw interpolation',len(Z),gap)
        assert min(gap[:3])>0 and min(gap[3:])>-1.e-8
        # III and IV do not depend on the field at all. Check them algebraically.
        for row in a:
            for s,test in zip([-1,1],row):
                assert F(float(test[3]))>=s*R(0,0,0)
                assert F(float(test[4]))>=-F(1,24)
        print('verified both field-independent coefficients exactly')
    finally:clean()
if __name__=='__main__':run()
