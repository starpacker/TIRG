"""Coefficient-wise outward majorants for affine initial transport."""
import sys,math
from pathlib import Path
from mpmath import iv
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'goal03r3/weakdual'))
from wick import make
import trialprice
iv.dps=43
R=iv.mpf
def norms():
    # Work from uncombined ordered orbit coefficients, including repeats.
    count,K,q,link,key,rows=trialprice.coefficients()
    from collections import Counter
    zero=(0,0,0)
    A,W,D=rows[48]
    L=A
    ca=Counter()
    T=R(0)
    for (i,j,k),n in link.items():
        v=W[key(i,j,k)]
        assert v>=0
        if k==zero:
            L-=3*n*v/q[i]
            if i!=zero:assert 3*v<R('.03133')
        T+=n*v*v/(q[i]*q[j]*q[k])
        if zero in (i,j,k):continue
        ca[i]+=n*v*v/math.prod(K[h]+R('1.6') for h in (i,j,k))
    z=A*A/q[zero]+6*T
    V=sum(ca.values())
    assert 6*V<R('.004833')
    assert all(hi/count[i]<V*R('.118')**2 for i,hi in ca.items())
    assert R('.168')<L<R('.16801')
    assert 0<z<R('.03138')
    assert W[zero,zero,zero]<R('.008755')
    assert -sum(D[i]*n/q[i] for i,n in count.items())<R('.0063')
    assert R('-.000768')<D[zero]<0 and all(R('-.00436')<y<0 for y in D.values())
    print('linear, z, nonzero variance',*[float(x.b) for x in [L,z,6*V]])
    sf=make(118)(16)
    M=R(sf.numerator)/sf.denominator*R('.004833')**8
    assert M<R('4.95e-8')
    print('16th moment',M)
def cells(h=10):
    # r in [0,30], |t| in [0,6], exact intervals for monotone factors
    v=[R(k) for k in ('.36','.92','.79','.125','.055')]
    w=[R('.17'),R('.26')]
    def test(r,t,tail=False):
        S=r+t*t
        q=1+r/2
        l=R('.16801')+R('.03133')*r
        a=R('.008755')
        b=l*l/2/q
        y=l*t+a*t**3
        c=t*r/3
        j=abs(t*t-2*r)*t/6
        f=iv.sqrt(r)/6
        # half weight as a function of T, maximum at 3.6
        m=min(max(R('3.6'),S.a),S.b)
        scale=iv.exp(R('.15')*m-m*m/48)
        tab=[R('.016')+R('.0063')+R('.00436')*r+b+l*a*t**4+a*a*t**6/2+y**4/24+
                     ((j*c+3*f*(j+c)+18*f*f)/q+t**4/6)*b,
              R('.016')*l*t+a*t**3+y**3/6+(j+3*f)*l/q,
              R('.5')+y**2/4,y/6,R(1)/24,b*t+(c+3*f)*b/q,l/q]
        if tail:
            # S>=30 -> r<=S, t<=sqrt(S), q>=1. j<= S^(3/2)/3.
            assert r.a==R(0) and t.a==R(0)
            scale=iv.exp(R('.15')*30-R(900)/48)
        return [(z*scale).b for z in tab]
    box=[R(0)]*7
    fail=0
    def visit(a,b,c,d,depth):
        nonlocal box,fail
        z=test(R([a,b])/h,R([c,d])/h)
        if all(x<y for x,y in zip(z,v+w)):
            box=list(map(max,box,z))
        elif depth:
            m=(a+b)/2;n=(c+d)/2
            for u,l in [(a,m),(m,b)]:
                for y,g in [(c,n),(n,d)]:visit(u,l,y,g,depth-1)
        else:
            raise ValueError((a,b,c,d,[float(x) for x in z]))
    for i in range(0,30*h,h):
        for j in range(0,6*h,h):visit(i,i+h,j,j+h,6)
    outside=test(R([0,30]),R([0,6]),True)
    assert all(x<y for x,y in zip(outside,v+w))
    print('core envelope, outer',*[list(map(float,u)) for u in [box,outside]])
    for p,cap in [(v,R(6)),(w,R('.25'))]:
        def P(x):return sum(u*x**i for i,u in enumerate(p))**2
        # ratio (P-cap)/x^16; outside x>=4 bound by P/x^16
        f=P(R(4))/4**16
        for j in range(4000):
            hi=P(R(j+1)/1000)
            if hi<cap:continue
            assert j>=100
            f=max(f,((hi-cap)/(R(j)/1000)**16).b)
        print('cap, pointwise tail cost, integrated upper',cap,f.b,(f*R('4.95e-8')).b)
if __name__=='__main__':
    assert __debug__
    norms()
    cells()
