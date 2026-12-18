"""Upper limits on the exact linear Donsker-Varadhan values, no sampling."""
from mpmath import iv
iv.dps=50
R=iv.mpf
log=iv.log
def A():
    # Hermite interpolation matches the support endpoint and a double interior node.
    M=R('.0034999946')
    u=R('1.280266e-5')
    b=R('2.36')
    x=(u*b-M)/(b-u)
    p=(u-x)/(b-x)
    q=(-u-x)/(b-x)
    assert -b<x<-u<0 and 0<q<p<1
    t=log(p*(1-q)/(q*(1-p)))/(b-x)
    value=q*log(q/p)+(1-q)*log((1-q)/(1-p))
    check=t*u-log((1-p)*iv.exp(-t*x)+p*iv.exp(-t*b))
    assert abs(value-check)<R('1e-40')
    print('A interior node, p, q, optimal t on extremizer',*[float(z.mid) for z in (x,p,q,t)])
    print('A affine DV ceiling',value.b)
    return value.b
def B():
    # Rounded inputs from the reverse B calculation and bound.py.
    u=R('1.222227e-5')
    k,s=R('.94062'),R('.022949')
    passive=R('1.7023895e-6')
    orbit=R('1.80443e-5')
    single=R('4.17842e-5')
    b=R('.48')
    tv=R('3.26155e-8')
    fourth=R('2.608136e-8')*4*b*b
    loss=k*27*fourth/(256*b**3)+b*tv
    m=k*passive-s*orbit
    assert m>0
    sigma=iv.sqrt(k*single**2/m)
    print('B hinge second, effective amplitude, clip and TV',*[float(z.mid) for z in (m,sigma,loss)])
    a=(2*u+loss)*sigma/m
    assert 0<a<1
    t=-log(1-a)/sigma
    T=R(165)
    z=-T*(u+loss)+m*(T*sigma-1+iv.exp(-T*sigma))/sigma**2
    assert T*u<log(1+z)
    h=T*max(u+loss,m/sigma-u-loss)
    assert h<1
    cost=h*h/(2*(1-h))
    simple=m*(a+(1-a)*log(1-a))/sigma**2+cost
    print('B a, support maximizer, T, fee, objective upper at T',*[float(z.mid) for z in (a,t,T,cost,T*u-log(1+z))])
    print('B elementary affine DV ceiling',simple.b)
    # Bracket the zero of the exact numerator of the derivative.
    assert u*(m/sigma-u-loss)<m*iv.exp(-T*sigma)
    def f(t):
        e=iv.exp(-t*sigma)
        w=1-t*(u+loss)+m*(t*sigma-1+e)/sigma**2
        g=u*w+u+loss-m*(1-e)/sigma
        assert w>0
        return t*u-log(w),g
    lo,hi=R(0),T
    assert f(lo)[1]>0 and f(hi)[1]<0
    for _ in range(105):
        x=(lo+hi)/2
        if f(x)[1]>0:lo=x
        else:
            assert f(x)[1]<0
            hi=x
    support=R([lo.a,hi.b])
    value=f(support)[0]
    print('B upper envelope stationary point',support)
    print('B affine DV ceiling',value.b)
    assert value<simple<R('.000372206')
    return value.b
if __name__=='__main__':
    assert __debug__
    a,b=A(),B()
    assert a<R('9.42054e-8')
    print('illustration only with held upper endpoints', (log(R('.0034384722')/a)+2*log(R('.0103871893')/b)).a)
