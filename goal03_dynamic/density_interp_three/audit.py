"""Independent algebra checks, plus high-precision scalar paths through four interpolated convolutions."""
from bound import *
import mpmath as mp
from itertools import combinations_with_replacement
mp.mp.dps=78
def mpv(t):
    t=F(t)
    return mp.mpf(t.numerator)/t.denominator
def verify_formula():
    for j in range(5):
        X=[F(14,35)]+[4*h*(1+2*min(r,3))*F('83.974')for r in range(1,j+1)]
        P=sum(prod(t)for t in combinations_with_replacement(X,15-j))
        assert homogeneous(X,15-j)==P
        # Generate a normalized degree-18 Legendre polynomial by differentiating x^18(x-1)^18.
        for b in (1,2,3):
            x=F(b,4)
            poly=[sum((-1)**(n-k)*comb(n,k)*comb(n+k,k)*x**k for k in range(n+1))for n in range(19)]
            val,cap=point(b)
            assert abs(poly[-1])==val
            l=sum((2*r+1)*a*a for r,a in enumerate(poly[:18]))
            assert (cap-F(1,D))**2<l<=cap**2
    import vertex
    _,op2=vertex.operators()
    assert op2==M0['matrix'] and vertex.scale==M0['scale']
def path_test(freq):
    X,W=mp.gauss_quadrature(18,'legendre')
    pts=[(x+1)/2 for x in X]
    wt=[w/2 for w in W]
    r=[mpv(x)for x in freq]
    def true(k,x):
        # Matrix exponential divided differences for strictly distinct frequencies.
        return sum(mp.exp(-r[i]*x)/prod(r[j]-r[i]for j in range(k+1)if j!=i)for i in range(k+1))
    @cache
    def projection(x):
        if x in pts:return [mp.mpf(x==y)for y in pts]
        return [prod((x-y)/(t-y)for y in pts if t!=y)for t in pts]
    def evalp(X,x):return mp.fdot(X,projection(x))
    inp=[true(0,t)for t in pts]
    rho=[];mu=mp.mpf(0)
    for j in range(len(freq)):
        if j:
            Y=[t*sum(w*mp.exp(-t*r[j]*(1-z))*evalp(inp,t*z)for w,z in zip(wt,pts))for t in pts]
            bound=mu+mpv(gauss(max(freq[:j+1]),j-1))/fac(j-1)
            assert max(abs(x-true(j,t))for x,t in zip(Y,pts))<bound
            inp=Y
        else:bound=mp.mpf(0)
        e=mpv(interp(j,freq[:j+1]))/fac(j)
        mu=e/mp.sqrt(37)+bound
        vals=[true(j,t)for t in pts]
        for x in (mp.mpf(0),mp.mpf('.25'),mp.mpf('.5'),mp.mpf('.75'),mp.mpf(1)):
            g=abs(mp.legendre(18,2*x-1))
            ratio=abs(true(j,x)-evalp(vals,x))/(e*g)
            assert ratio<1
            rho.append(float(ratio))
            if 0<x<1:
                a,b=point(int(4*x))
                assert abs(true(j,x)-evalp(inp,x))<mpv(a)*e+mpv(b)*bound
            if x:
                rms=mp.sqrt(x*sum(w*(evalp(inp,x*t)-true(j,x*t))**2 for w,t in zip(wt,pts)))
                assert rms<mu
    return max(rho)
if __name__=='__main__':
    sys.path.insert(0,str(folder/'density_time_guard'))
    verify_formula()
    assert generate()==load('density_interp_three/checked.json')
    for i in (0,2):
        L=[4*h*q(legs[i])]+[4*h*(n*F('2.974')+c*9)for n,c in ((3,25),(5,39),(7,59),(3,23))]
        print('scalar ratio',path_test(L))
    print('OK')
