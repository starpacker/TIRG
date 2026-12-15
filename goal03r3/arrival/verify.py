"""Radial arrival at the frozen MH step. Exact fractions, no samples."""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def poly(*coeff):
    return [Q(x) for x in coeff]


def add(*terms):
    return [sum(u[i] for u in terms if len(u)>i) for i in range(max(map(len, terms)))]


def scale(c, u):
    return [Q(c)*x for x in u]


def mul(u, v):
    a = [Q(0)]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v):
            a[i+j] += x*y
    return a


def sq(u):
    return mul(u,u)


def check(label, u, low=0):
    assert u[0]>Q(low) and all(x>=0 for x in u)
    print(label, 'ascending powers',*[str(x) for x in u])


def main():
    modes = [k for k in product(range(-3,4), repeat=3) if sum(a*a for a in k)<=9]
    bare = [1+9*sum(a*a for a in k) for k in modes]
    assert len(modes)==123 and max(bare)==82
    assert sum(Q(1,x) for x in bare)**2/8 < 3
    # Chain length for multiplication by cos(2 k.theta), k=(1,2,0).
    assert (4*1)**2+(4*2)**2 > 6**2
    assert Q('.02')**2*Q('12.2')*82**2 < Q('5.74')**2
    assert Q('.81')**2/(4*Q('.01')/6) == Q('98.415')
    h,R,c = Q('.001'),Q(150),Q('.0171')
    assert c*c>4*h*Q('.073')
    p,m = poly(1,1),poly('1.09','.13')
    lin = add(scale('1.1',m),p)
    check('radial bound',add(scale(h*Q('.99')*R/6,mul(sq(m),m)),scale(-1/R,lin),[-c]))
    assert 3*Q('.000165')*R*Q('1.09')**2 > Q('1.1')/R
    # 1+p^4/2 >= p(3/2+a/2+2a^2).
    w = poly('1.5','.5',2)
    assert add([1],scale('.5',sq(sq(p))),scale(-1,mul(p,w)))==poly(0,0,'.5',0,'.5')
    H = add(scale(1/(4*h*Q('.99')*R),mul(m,add([c],scale(1/R,lin)))),
            scale(Q('20.5')/R**2,sq(m)))
    F = scale('5.74',sq(m))
    gain = add(scale(c/2,F),scale(h/4,sq(F)))
    lower = add(scale(h*R/6,w),scale(-1/R,add(m,p)))
    check('reverse radial residual',lower)
    check('reverse excess over Hx and active correction',
          add(scale(1/(4*h),sq(lower)),scale(-1,H),scale(-1,gain)),'.009')
    assert Q('.0625')+Q('.009')>Q('.063')
    # Gaussian integration followed by a union bound, log(1000)<7, log(64)<5.
    assert sum(Q(7)**k/factorial(k) for k in range(16))>1000
    assert sum(Q(5)**k/factorial(k) for k in range(10))>64
    assert (Q('.0625')-Q('.06249'))*R**4>3+1
    margin = (Q('.999')*Q('.073')-Q('.07249'))*R**4-Q(123,2)*7-5
    assert margin > 1
    print('log slack for union of all 64 arrivals',margin)


if __name__=='__main__':
    main()
