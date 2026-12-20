"""Two exact Hermite blocks in the FIRST VARIATION, not a bound at unit deformation."""
from mpmath import iv as I
from fractions import Fraction as F
from math import factorial
from trial import solve
import json

I.dps=55
R=I.mpf
def endpoints(x):
    def frac(y):
        s,m,e,_=y
        return (-1)**s*m*F(2)**e
    lo,hi=map(frac,x._mpi_)
    assert hi-lo<F('1e-21')
    from coercive import top
    return [top(lo,22,True),top(hi,22)]
def avg(s,t):
    if abs(s-t)<R('1e-28'):
        assert s==t
        return I.exp(-s)
    return (I.exp(-s)-I.exp(-t))/(t-s)

def sector(n,r):
    h=R('.004')
    m=R('2.974')
    a,d,c=[m+k for k in (9,18,45)]
    l=R('.824') if n==1 else R('.5')
    nu=m*n
    p=[a,d,a+d,d+d]
    P=a+2*d+c
    deg=[(1,0),(0,1),(1,1),(0,2)]
    W=((6,-4,1),(-4,1,0),(1,0,0))
    x,y=[R(r[k]) for k in ('x','y')]
    coeff=[-2+x-y,2-x,y,R(0)]
    for i,j,v in [(0,1,3),(1,0,-3),(2,1,1),(1,2,-1),(0,3,1),(3,0,-1)]:
        di,dj=sum(deg[i]),sum(deg[j])
        for u,row in enumerate(W,1):
            for t,w in enumerate(row,1):
                if not w:continue
                A=avg(h*u*p[i],h*u*(P-p[i]))
                S=avg(R(0),h*t*p[j])
                S1=avg(R(0),h*t*(p[j]+nu))
                Q=(A-avg(h*u*p[i],h*u*(P-p[i]+nu)))/nu
                T=(A-avg(h*u*(p[i]+nu),h*u*(P-p[i])))/nu
                assert Q>0 and T>0
                lag=dj*A*(S1-p[j]*(S-S1)/nu)-p[j]*S*((4-di)*Q+di*T)
                for k in range(2):
                    coeff[k]+=w*v*deg[i][k]*lag/3
                coeff[3]-=w*v*p[j]*di*T*S/3
    coeff=[l*z for z in coeff]
    g=[1,2,1,1]
    q=[a,d/2,c,nu]
    # Exact-gradient projection under the comparator.
    z=sum(qi*gi*ci for qi,gi,ci in zip(q,g,coeff))/sum(qi*gi**2 for qi,gi in zip(q,g))
    cost=sum(qi*(ci-gi*z)**2 for qi,gi,ci in zip(q,g,coeff))
    curl=sum(q[i]*q[j]*(g[i]*coeff[j]-g[j]*coeff[i])**2 for i in range(4) for j in range(i))
    assert abs(curl-(P+nu)*cost)<R('1e-21')
    # Cubic orbit has 24 orientations including complex conjugates.
    scale=2*factorial(n)/(m**n*a*d*d*c*24)
    hs=[-(u-mul*z)/nu for u,mul in zip(coeff,g)]
    assert abs(sum(qi*hi for qi,hi in zip((a,d,c),hs))-coeff[3]+z)<R('1e-20')
    curl_term=n*R('.04')*sum(ki*hi for ki,hi in zip((9,18,45),hs))
    isolated=R('-.04')*63*a
    return dict(component_coefficients=list(map(endpoints,coeff)),
                zero_wedges=list(map(endpoints,hs[:3])),
                static_cost_coefficient=endpoints(curl_term),
                three_form_coefficient=endpoints(-curl_term/isolated),
                best_gradient_coefficient=endpoints(z),
                L2_mod_gradient=endpoints(I.sqrt(scale*cost)),
                curl_L2=endpoints(I.sqrt(scale*curl)))
def main():
    r=solve()
    from coercive import modes
    from itertools import permutations,product
    a=(1,0,0)
    d=(-1,-1,0)
    c=(1,2,0)
    def orbit(word):
        return {tuple(tuple(i[j]*s[k] for k,j in enumerate(p)) for i in word)
                for s in product([-1,1],repeat=3) for p in permutations(range(3))}
    assert len(orbit((a,d,c)))==24
    # dB:delta_0(J) multiplier with J=d^2 M_(n-1) dX_{-a} wedge dX_{2b} wedge da
    u,v,t=(-1,0,0),(2,2,0),a
    def add(x,y):return tuple(i+j for i,j in zip(x,y))
    assert add(u,v)==c and modes[u]-modes[v]==-63
    assert add(v,t) not in modes and modes[u]==modes[t]
    assert all(modes[add(i,d)]!=0 if add(i,d) in modes else True for i in (u,v,t))
    return dict(law='Gaussian comparison at zero deformation; not physical mu',
                one_zero=sector(1,r),two_zeros=sector(2,r))
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
