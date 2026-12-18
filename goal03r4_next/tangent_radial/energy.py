"""Deterministic velocity recursion. All upper bounds rounded in intervals."""
from pathlib import Path
from functools import lru_cache
import math,sys
from weights import variance,Q,A,F,rad
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tangent_source'))
import price as t
from mpmath import iv
R=iv.mpf;sq=iv.sqrt
iv.dps=43
def rr(a):
    v=F(a)
    return R(v.numerator)/v.denominator
def ps(x):return float(x.b)
M=R(2000);Z=R('.62632568');h=R('.001');sigma=sq(2*h)
gamma=rr(t.B)
# invariant weights via cone constraint ||z||² <= M0 z.b, z=H_perp C'(x) H_perp b
def diagonal():
    d=[1-F(q,1000) for q in Q]
    m=146
    assert M*R('42.508')/4<m*m
    c=F(1000)
    # y=c*w lies between roots of y²-[(1-d²)/h + m d] y + m²/4 <=0.
    def maxx(f):
        return max(j for j in range(1,500) if j*j-((1-f*f)*1000+m*f)*j+F(m*m,4)<=0)
    c=min(F(maxx(f))/(a*a) for f,a in zip(d,A))
    def price(f,a):
        g=lambda y:y*y-((1-f*f)*1000+m*f)*y+F(m*m,4)
        j=min(j for j in range(1,500) if g(F(j))<=0)
        u=max(F(j),a*a*c)
        assert g(u)<=0 and u<1000
        return u/c
    return [price(f,a) for f,a in zip(d,A)]
@lru_cache(None)
def static():
    w=diagonal()
    assert iv.exp(R('.54'))/Z<R('2.74')
    packs=[]
    for v in [[F(1)]*len(w),w]:
        mu,var=variance(v)
        packs.append((rr(mu),sq(R('2.74')*rr(var)),sq(rr(max(v)))))
    return w,packs
def b4():
    # Gaussian comparison for the affine initial velocity from tangent/fiber.py
    u=R('2.74')
    r=[R(1)]
    for j in range(1,9):
        r.append(sum(r[j-l]*sum((2/(R(q)+R('.6')))**l for q in Q) for l in range(1,j+1))/(2*j))
    r8=sq(sq(sq(r[-1]*math.factorial(8)*u)))
    y8=sq(sq(sq(105*u)))/sq(R('1.6'))
    u4=sq(sq(u*R('9.94e-5')))
    bound=R('.16801')*u4+(R('.0142')+R('.000982')*r8)*(y8+R('2.18')*sq(r8))
    print('affine L4 upper, via r8, t8, u4',*map(ps,(bound,r8,y8,u4)))
    assert bound<R('.128')
    return bound
def cut():
    # min cutoff for the integral of V b². V = ∫ x⁴.
    return [(R(k),sq(2*iv.exp(R('.30')*sq(R(k))-R(k)/24)/Z)/(R(1)/24-R('.15')/sq(R(k)))) for k in range(200,1201,20)]
def choice(buf,x,y):
    return min((c*x*x+v*y*y).b for c,v in buf)
@lru_cache(None)
def tail(wgroup):
    # Gaussian MGF for the quadratic L = ||W^{-1/2} A x||².
    w=([F(1)]*len(Q),static()[0])[wgroup]
    scale=[rr(a*a/p)/(R(q)+R('.6')) for q,a,p in zip(Q,A,w)]
    out=[]
    for i in (10,17,23,29,33,37,40,43):
        rate=R(i)/(100*max(x.b for x in scale))
        mgf=R('2.74')/sq(math.prod(1-2*rate*e for e in scale))
        for k in range(4,43,2):
            thresh=(iv.log(mgf)+k)/rate
            out.append((thresh,sq(2*iv.exp(-R(k)))/rate))
    return out
def launch():
    from current import certify
    xs=certify()
    return t.y0(*xs[:5],{6:xs[5:9]})
def row(source,z):
    # Even/odd two-signed Gaussian exponential, at times <= B.
    def r(n):
        v=[rr(x) for x in z[n]]
        k=list(map(rr,t.transition(n)[-1]))
        return v[-1]+gamma*sum(x*u for x,u in zip(v,k))
    mu2,mu4=r(2),r(4)
    # nonlinear moment covariance calculated using the random prefix coefficients only
    a=R('1.000148')
    b=R('.01719')
    assert (iv.exp(gamma)+iv.exp(-gamma))/2<a and (iv.exp(gamma)-iv.exp(-gamma))/2<b
    k2=a*rr(z[2][1])+b*rr(z[2][0])
    k4=a*a*rr(z[4][2])+2*a*b*rr(z[4][1])+b*b*rr(z[4][0])
    def upper(pair):
        m,v,p=pair
        return min((p*p*gamma*mu2).b,(m*k2+v*sq(k4)).b)
    total=rr(t.charge(z,2,1))*a+rr(t.charge(z,2,0))*b
    # E[gamma² kappa⁴] <= B sum G_j E[gamma O^(4-2j)E^(2j)]
    g=[gamma*rr(t.transition(4)[-1][l])+int(l==2) for l in range(3)]
    f4=gamma*sum(r*rr(t.charge(z,4,l)) for l,r in enumerate(g))
    return [sigma*sq(total),sigma*sq(sq(f4)),*(sigma*sq(upper(x)) for x in source)]
def bad(T):
    # At V=∫x⁴>M take accepted velocity 0. Price its score by L1, with no rejection denominator.
    bound=R(0)
    for j in range(25):
        k=M*2**j
        u=2*k
        # ||C(x)|| <= B4^.25 V^.75 /6, ||C(z)|| <= B4 ||z||³/6.
        def G(y): return 82*y+R('42.508')*y**3/6
        X=sq(sq(u))
        g=G(X)
        J=82+R('3.26')*sq(u)
        assert R('3.26')**2>=R('42.508')/4
        y=X+h*g+sigma*12
        D=(G(y)+g+sigma*J*12)/2
        m=(1+h*J)/sigma + D
        v=sq(iv.exp(R('.3')*sq(k)-k/24)/Z)
        bound+=v*(m*T+10)
        if j==24:
            assert m>0
            bound+=v*(m*T+10)
    return bound
def run(z,label):
    assert __debug__
    print('moments',label)
    w,pack=static()
    H=sq(rr(max(w)))
    print('weights',[(q,round(float(v),8)) for q,v in sorted(set(zip(Q,w)))])
    print('weighted moments',[[ps(v) for v in t] for t in pack])
    t2=R('.00960804');t4=b4()
    a2=b2=a4=R(0)
    cap=cut()
    print('i, total2, nonzero2, weighted2, total4, nonzero4, radial2, source2, leak2')
    for j in range(16):
        assert rr(z[2][0]+z[2][1])<2
        S,U,N,D=row(pack,z)
        leak=h/2*sq(choice(cap,t2,t4))
        r0=sq(R('2.74')*3/R('1.6')**2)
        rd=sq(min(choice(tail(0),a2,a4),choice(tail(1),b2,H*a4)))+rr(abs(rad(1)))*sq(r0)*t4
        print(j,*map(ps,(t2,a2,b2,t4,a4,rd,S,leak)))
        a2+=N+leak
        a4+=U+h/2*sq(M)*t4
        b2+=D+H*leak
        t2+=S
        t4+=U
        z=t.advance(z)
    print('bad total TV',ps(16*bad(t2)))
    assert t2<R('.025') and 16*bad(t2)<R('4e-12')
if __name__=='__main__':
    run(launch(),'forcing')
