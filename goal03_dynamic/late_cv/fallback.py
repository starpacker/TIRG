"""A stationary late-channel bound by a radial transport dual, without any new ranks."""
import os,json,sys
from fractions import Fraction as F
from pathlib import Path
from math import ceil
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'hodge_force'))
from transfer import np,root,upper,up,show
q0=F('2.974')
qa=q0+9
weights={6:F(2100),10:F(3),14:F('.0005')}
def ub(x):
    y=np.nextafter(float(x),np.inf)
    assert F(float(y))>=x
    return y


def atan(x,n):
    return sum(F((-1)**i,(2*i+1)*x**(2*i+1)) for i in range(n))
pi0=16*atan(5,40)-4*atan(239,11)
pi1=16*atan(5,41)-4*atan(239,10)


def half_gamma(x):
    """Intervals for exp(-x) and erfc(sqrt x), integer outward summation."""
    T=10**90
    assert 0<=x<=70
    a,b=x.numerator,x.denominator
    lo=hi=T
    e0=e1=h0=h1=0
    for j in range(320):
        e0+=lo
        e1+=hi
        h0+=lo//(2*j+1)
        h1+=-((-hi)//(2*j+1))
        lo,hi=((-a*hi)//(b*(j+1))),-((a*lo)//(b*(j+1)))
    assert hi>=lo>=0 and h0>=0
    C0=1-2*root(x/pi0,2)*F(h1+hi,T)
    C1=1-2*(root(x/pi1,2)-F(1,10**26))*F(h0,T)
    return (F(e0,T),F(e1+hi,T)),(max(C0,F()),min(C1,F(1)))


def gaussian(u,d):
    # Tail, first truncated moment and power-12 exceedance charge.
    a=(q0 if d==1 else qa)/2
    v=a*u*u
    (e,E),(g,G)=half_gamma(v)
    if d==1:
        m0=e/root(pi1*a,2)
        m1=E*root(1/(pi0*a),2)
        prob0,prob1=g,G
        h=G
        x=E*root(v/pi0,2)
    else:
        prob0,prob1=[w*(1+v+v*v/2) for w in (e,E)]
        y=u*(v*v+5*v/2+F(15,4))
        m0=F(15,16)*g/root(a/pi0,2)+e*y/2
        m1=F(15,16)*G*root(pi1/a,2)+E*y/2
        h=prob1
        x=E*v**3/2
    if v:
        for j in range(6):
            h=(F(d,2)+j)*h+x
            x*=v
        h/=v**6
    return prob0,prob1,m0,m1,h


def grid(d,n):
    dx=F(1,10)
    tab=[gaussian(i*dx,d) for i in range(n+1)]
    w=[F()]*(n+1)
    for i,(x,y) in enumerate(zip(tab,tab[1:])):
        p=x[1]-y[0]
        a=x[0]-y[1]
        w[i]+=max(F(),(i+1)*p-(x[2]-y[3])/dx)
        w[i+1]+=max(F(),(x[3]-y[2])/dx-i*a)
    return np.array([ub(i*dx) for i in range(n+1)]),[F(ceil(v*10**26),10**26) for v in w],tab[-1][-1]


def knots():
    points=sorted(set([F(i,100) for i in range(0,101,4)]+[F(i,100) for i in range(100,401,6)]
                      +[F(i,10) for i in range(40,81)]+[F(i,4) for i in range(32,65)]
                      +[F(i,2) for i in range(32,65)]))
    # Build the penalty minorant, using the same affine lower function at both
    # ends of each interval. The first interval uses the constant zero.
    val=[sum(w*s**p for p,w in weights.items()) for s in points]
    for j,(x,y) in enumerate(zip(points,points[1:])):
        m=(x+y)/2 if j else F()
        for h,s in enumerate([x,y]):
            tangent=sum(w*m**(p-1)*(m+p*(s-m)) for p,w in weights.items())
            val[j+h]=min(val[j+h],tangent)
    return np.array([ub(s) for s in points]),np.array([-ub(-x) for x in val])


def objective():
    G,w,tail1=grid(1,60)
    Z,v,tail2=grid(6,34)
    s,h=knots()
    top=np.zeros((len(G),len(Z)))
    angles=[F(i,1000) for i in range(0,501,5)]+[F(i,100) for i in range(51,101)]
    c=ub(root(F(1,216),4))
    for a,b in zip(angles,angles[1:]):
        x=up(G[:,None]+up(ub(root(1-a*a,2))*s))
        y=np.maximum(1e-100,up(Z[:,None]+up(ub(b)*s)))
        x2=up(x*x)
        x4=up(x2*x2)
        x9=up(up(x4*x4)*x)
        sy=up(up(np.sqrt(y)))
        assert (np.nextafter(sy*sy,-np.inf)>=y).all()
        y15=up(c*up(y*sy))
        wmin=-ub(-(1+9*a*a))
        wmax=ub(1+9*b*b)
        lower=np.nextafter(np.where(h>=0,wmin,wmax)*h,-np.inf)
        block=up(up(x9[:,None,:]*y15[None,:,:])-lower)
        top=np.maximum(top,block.max(-1))
    value=sum(u*r*F(float(x)) for t,u in zip(top,w) for x,r in zip(t,v))
    assert weights[14]*32**3>9 and F(6,5)**11<9
    # Radius dilation and all tails.
    extra=(tail1+tail2)*40**11
    return value,extra


def report():
    assert __debug__
    d=json.loads((here.parent/'channel'/'rates.json').read_text(encoding='utf8'))
    assert F(d['shift'])==1
    fee=sum(v*F(d['bounds'][str(p)]['cost']) for p,v in weights.items())
    v,t=objective()
    m=fee+v+t
    return dict(multipliers={p:str(x) for p,x in weights.items()},channel_charge=show(fee),
                dual_integral=show(v),tail=show(t),moment_upper=show(m),
                L_three_halves_upper=show(root(m*m,3)))


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
