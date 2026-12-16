"""Static deterministic inputs and exact sparse polynomial identities only."""
from pilot import *
from fractions import Fraction as Rat
import kernel
def modes():
    T=[1+v*0 for v in V[:,0]]
    a0=[1-Rat('.001')*(Rat('2.67')+int(k)) for k in K]
    w=[(1+1/x)*(Rat('2.67')+int(k)) for x,k in zip(a0,K)]
    F=lambda p,l,r: Rat(int(K[l]+K[r]-K[p]),100)
    def exact(p,l,r):
        c=(w[p]*F(p,l,r)+w[l]*F(l,p,r)+w[r]*F(r,l,p))/(w[p]+w[l]+w[r])
        return F(p,l,r)-c
    for p,l,r,f in zip(k,i,j,coef):
        assert w[p]*exact(p,l,r)+w[l]*exact(l,r,p)+w[r]*exact(r,p,l)==0
        assert abs(float(exact(p,l,r))-f)<2.e-15
    print('quadratic direction, exact unordered pairs',len(k))
def field_trig(t):
    z=np.arange(123)[None,:]
    r=np.arange(8)[:,None]
    p=np.cos((r+t+1.)*(z+t))
    return np.column_stack(((p[:,:61]+1j*p[:,62:])/np.sqrt(2),p[:,61],(p[:,:61][:,::-1]-1j*p[:,62:][:,::-1])/np.sqrt(2)))
def run():
    tmp,fn=kernel.prepare()
    x=field_trig(.7)/np.sqrt(Q)
    y=(1-.001*Q)*x+.03*field_trig(.1)
    U,_V,e,G,H,f,J,dx,dy,J0=fn(x,y)
    X=space(x);Y=space(y)
    Jhi=-.0005*spec(Y*Y*space(spec(Y**3)/6))
    Jfft=spec((X+2*Y)*(Y-X)**2/6-.0005*Y*Y*space(H))-.001*(1+K)*H
    def check(name,u,v):
        err=abs(u-v).max()
        assert err<2.e-12
        print(name,err)
    check('D',dx,D(x))
    check('J0',J0,Jfft-Jhi)
    check('J',Jfft,J)
    check('W',inner(W*x,dx),0)
    xi=(y-x+.001*G)/np.sqrt(.002)
    c=np.sqrt(.0005)
    b=dy/a
    for theta in [0.,.37,1.]:
        eta=xi-c*theta*f
        v=inner(b,eta)+c*(theta*inner(f,b)-inner(dy,(G-q*x)/a+H-q*y))
        check('joint '+str(theta),v,inner(dy,xi-c*(G+H)))
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(fn.library._handle)
    tmp.cleanup()
if __name__=='__main__':
    modes()
    run()
