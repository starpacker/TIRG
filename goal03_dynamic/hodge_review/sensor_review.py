"""Independent positive-series bounds for the hidden-control parameters and moments."""
import check as a
from fractions import Fraction as F
from math import ceil
import json
s=a.rt
ref=json.loads((a.parent/'hodge'/'sensor.json').read_bytes())

def up(x):
    return F(ceil(x*a.prec),a.prec)

def cube(x):
    t=ceil(a.prec**3*x)
    b=1<<((t.bit_length()+2)//3)
    l=0
    while b>l+1:
        c=(b+l)//2
        if c**3>=t:b=c
        else:l=c
    assert b**3>=t
    return F(b,a.prec)

def exp(x):
    n=280
    y=abs(x)
    assert y<n
    z=t=F(1)
    for i in range(1,n+1):
        t=t*y/i
        z+=t
    return up(z+t*y/(n+1-y) if x>=0 else 1/z)

def tail(L):
    b=F('.453')
    u=1476/b
    return up(1476*s(L*u)*exp(F('.012')*(u-L))/(b*L-1476))

def moments():
    curl=max(F(1,625)*sum((a.K[i]-a.K[l])**2 for i,l in enumerate(a.pair[m]) if l!=None)
             /a.K[m] for m in a.ix if a.K[m])
    assert curl==F('6.8832')
    out=[]
    for p,M,j,c,C,H in [(4,F('1.260486'),455,F('.165'),2010,4250),(6,F(4250),505,F('.110'),11110000,31600000)]:
        low=1-F('.02')*F('1.529')*s(j)
        assert low-j*F('.02')**2>=c
        # The 1e-36 rounding in exp, before multiplication by 50000^6,
        # slightly weakens the tails. Account for it explicitly.
        e=j*exp(F('95.324')-F('.3')*j)+F('.81')*tail(10000)
        rhs=F(p,8)*curl*(j*M+50000**(p-2)*e)
        rad=(rhs+F('.008')*50000**p*e)/(1-F('.0004')*j/low)
        nz=rhs+F('.008')*50000**p*e/(1-c)
        assert rad<H and nz<C
        out.append(dict(p=p,weighted_nonzero=a.fmt(nz),radial=a.fmt(rad)))
    return out

def prices(C):
    L,M=5400,375
    T=F('.012')
    v=F('.184')
    U=tail(L)
    A=M*exp(F('51.964')-F('.2')*M)
    d=exp(T*(F('.008')*M/F('.9514')-1))
    H4,H6=4250,31600000
    B=up(s(C)*(s(L)/2+F('.36')*s(M)))
    E=up(s(C)*s(s(L*U*H4))/2+F('.36')*s(11)*s(s(M*A*H4)))
    W=up(s(C)*s(s(123))*s(s(L)*H4+cube(s(L)*U*H6**2))/2+F('1.62')*s(11)*s(H4))
    J=up(s(C*123*H6)/6)
    p=q=F('.004')
    t=F()
    n=1024
    for i in range(n):
        x=F(i,n)
        y=(10+51*x+39*x**3)/100
        assert 0<=y<=1
        x+=F(1,n)
        h=up(T*d*(40*x+102*x*x+39*x**4)/400)
        z=up(h*(E+2*h*(W+2*h*J)))
        f=up(B*h)
        # Young with the exact rational g>0 (an independent choice).
        l=up(1+f*s(1/v))
        m=up((1-y)**2+f*f+f*s(v))
        g=s(F('1.26')*(l*v+m)/(1+v))
        p+=T*up(m*(1+z/g))/n
        q+=T*up(l*(1+z/g))/n
        t+=T*up(z*(z+g))/n
    return p,q,t

def camera(k):
    test=ref[k]
    c=F(test['geometry'])
    assert c=={'A':F('4.152'),'B':F('3.898')}[k]
    p,q,t=prices(c)
    verified={key:a.fmt(v) for key,v in zip(('hidden','visible','independent'),(p,q,t))}
    assert all(F(test[key])>=F(v) for key,v in verified.items())
    # Enlarge to the common coefficients for independent re-evaluation of U.
    p,q,t,l=(F(test[j]) for j in ('hidden','visible','independent','multiplier'))
    assert p<q and p+(q-p)/3<l
    def coeff(m):
        n=a.K.count(m)
        f=F(2,n) if m in (9,18,45) else 0
        return l*l/(4*(l-p-(q-p)*f))
    rows,gamma,report=a.assemble([coeff(m) for m in a.K])
    assert gamma<=F(test['gamma'])
    center,radius,report=a.mixed(rows,test)
    extra,_=a.high(rows,test)
    upper=t+gamma+center+radius+extra
    assert upper<=F(test['KL_upper'])
    return dict(prices=verified,gamma=a.fmt(gamma),first=a.fmt(center+radius),other=a.fmt(extra),KL_upper=a.fmt(upper))

if __name__=='__main__':
    print(json.dumps(dict(moment_upper=moments(),A=camera('A'),B=camera('B')),indent=2))
