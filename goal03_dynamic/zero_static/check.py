"""Joint static transport certificate. No stochastic integration or path inputs."""
from fractions import Fraction as F
from math import factorial, comb, prod, ceil
from itertools import permutations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent.parent
SCALE = 10**22
K = (9,18,45)
n = (6,12,24)
e = (1,2,1)
q0 = F('2.974')
q = tuple(q0+k for k in K)
alpha,beta = F('.00072697'),F('.00048048')


def up(x,p=F(1,2)):
    x,p = F(x), F(p)
    assert x>=0 and p>=0
    i,j=p.numerator,p.denominator
    y=ceil(x**i*SCALE**j)
    if not y:
        return F()
    l,h=0,1<<((y.bit_length()+j-1)//j)
    while h-l>1:
        m=(l+h)//2
        if m**j>=y:
            h=m
        else:
            l=m
    assert (h-1)**j<y<=h**j
    return F(h,SCALE)


def show(z):
    y=ceil(z*10**19)
    return f'{y//10**19}.{y%10**19:019d}'


def inputs():
    rad=json.loads((ROOT/'ten/radii.json').read_bytes(),parse_float=F)['W']
    w=rad['6']
    assert w<=F('.4762')
    row=json.loads((ROOT/'t228/checked.json').read_bytes())['sharp_displacement']
    H,b,d=map(F,[row['H'],row['beta'],row['d']])
    assert (H,b,d)==tuple(map(F,('12.64','.149','2.57')))
    h=H/50
    c=1-F('1.529')*h-F('.0486')/(1-b)
    m0=(1-h*d)/q0
    J=tuple(1+k*(c-h/d)-m0*(k+q0) for k in K)
    assert J==tuple(F(row['shell_prices'][str(k)]) for k in K)
    B=F(row['joint_budget_upper'])
    assert B<F('.026902') and F(row['e_upper'])<F('.000729')
    # A second quadratic estimate on precisely the same coupling.
    d0=F('.88')
    m=min((1-h*d0)/q0,*( (1+k*(c-h/d0))/(q0+k) for k in range(9,82,9) ))
    assert m>0
    r=F('.006391')
    w0=(up(r)+up(r+4*m*(F('.012608')+F('.000729'))))/(2*m)*up(1/q0)
    assert w0<F('.247')
    return J,B,w,w0


def orbit():
    base=((1,0,0),(-1,-1,0),(1,2,0))
    O={tuple(tuple(s[i]*leg[p[i]] for i in range(3)) for leg in base)
       for p in permutations(range(3)) for s in product([-1,1],repeat=3)}
    assert len(O)==24
    for j in range(3):
        legs={t[j] for t in O}
        assert len(legs)==n[j]
        for v in legs:
            rest=[tuple(g for i,g in enumerate(t) for _ in range(e[i]-(i==j))) for t in O if t[j]==v]
            assert len(rest)==len(set(rest))==24//n[j]
    return len(O)


def gamma_leg(t):
    # E |unit circular normal|^t. Only odd power required is 3.
    if t%2==0:
        return F(factorial(t//2))
    assert t==3
    return F(3,4)*up(F(22,7))


def gauss(a,p):
    return up(prod(gamma_leg(v*p) for v in a),F(1,p))*up(
        prod(Q**(-v) for Q,v in zip(q,a)))


def coeff(p):
    return up(sum(comb(p,2*j)*alpha**(p-2*j)*(beta**2/(2*q0))**j
                  *factorial(2*j)/factorial(j) for j in range(p//2+1)),F(1,p))


def first(J,B,w,w0):
    m=orbit()
    norms=[F(),F()]
    for i,v in enumerate(e):
        rest=tuple(y-(j==i) for j,y in enumerate(e))
        norms[0]+=v*v*gauss(rest,2)**2/(m*J[i])
        norms[1]+=v*v*gauss(rest,3)**2/(n[i]*J[i])
    return dict(W0_only=beta*w0*gauss(e,2)*up(F(1,m)),
                linear=up(B*norms[0])*coeff(2),
                linear_times_W0=beta*w*up(B*norms[1]))


def higher(J,B,w,r,l,p,y):
    m=sum(r)
    assert 2<=m<=4 and l in (0,1)
    # Choose exponents matching the three Hölder factors.
    h=F(p,p-1)
    a=3-F(m+l,2)-F(3,p)
    assert 0<a<m and a/2+(m+l-a)/6+F(1,p)==1
    u=[a*i/m for i in r]
    v=[i-z for i,z in zip(r,u)]+[F(l)]
    c=min([prod(up(F(2,k),F(i,m)/h) for k,i in zip(n,r))]
          +[up(F(2,k),1/h) for k,i in zip(n,r) if i*h>=2])
    value=c*up(F(1,2**m))*prod(comb(x,j) for x,j in zip(e,r))
    value*=gauss([x-j for x,j in zip(e,r)],p)*(beta if l else coeff(p))
    value*=up(w,m+l-a)*prod(up(z/(m+l-a),z/2) for z in v if z)
    value*=prod(up(B*Y/j,z/2) for Y,j,z in zip(y,J,u))
    return value,tuple(t/2 for t in u)


def report():
    assert __debug__
    J,B,w,w0=inputs()
    items=first(J,B,w,w0)
    y=tuple(map(F,('.25485','.52462','.22053')))
    assert sum(y)==1
    intercept=F()
    slope=[F()]*3
    rows={}
    for r in product(*(range(v+1) for v in e)):
        if sum(r)<2:
            continue
        for l in [0,1]:
            val,p,a=min((v,p,a) for p in [8,12,16,24]
                        for v,a in [higher(J,B,w,r,l,p,y)])
            assert sum(a)<1
            intercept+=val*(1-sum(a))
            for i in range(3):
                slope[i]+=val*a[i]/y[i]
            rows[''.join(map(str,r+(l,)))]=dict(p=p,at_y_upper=show(val))
    assert len(rows)==16
    items['higher_joint']=intercept+max(slope)
    total=sum(items.values())
    assert total<F('.00000112')<F('.0000025')
    return dict(target='E[(alpha+beta*(X0-.824))*Re(X_a X_c X_d^2)]',
                scope='continuous stationary active law, 123 real modes, g=.02',
                condition='Same W6 event and numerical assumptions as ten/PROOF.md',
                abs_coeff_caps=[str(alpha),str(beta)],J=list(map(str,J)),
                joint_quadratic_upper=show(B),W6=show(w),W0_L2_upper=show(w0),
                orbit_size=24,terms_upper={k:show(v) for k,v in items.items()},
                higher_support_at=list(map(str,y)),higher_intercept=show(intercept),
                higher_slopes=list(map(show,slope)),higher_support_terms=rows,
                absolute_upper=show(total),sign=None)


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
