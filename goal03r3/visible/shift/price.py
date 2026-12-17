"""Information in the B camera from *certified* weakdual RMS prices, if supplied.
Two arguments = upper bounds on the 64-step time-average squared even and
odd T4 residuals in 1e-9 units, before the .9 transfer.
"""
import sys,json
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from mpmath import iv
iv.dps=40
R=iv.mpf
sq=iv.sqrt
base=Path(__file__).resolve().parents[2]
def up(x):return x.b
def display(*args):print(*[a if isinstance(a,str) else float(up(a)) for a in args])
def constants():
    # See moments.py for all inputs. The upper and lower lines are independent.
    z=R('.03138')
    st=R('.24')
    low=R('.35949')
    g=R('.27463')
    v=R('.005497')
    assert g>st
    # The trial F(u,z) is bounded below on the entire real line.
    x=R('-1.6')
    q=(1-z/2+x+x*x/2)/2-(1+x)**2/6
    f=(1-z/2)*(1+x+x*x/2)+x**3/6+x**4/24
    hmax=abs(1+x+x*x/2+x**3/6)+z*abs(1+x)/2
    assert q>0 and f-hmax**2/(4*q)>R('.25')
    assert 1-z/2>R('.98')
    # Tail of the zero coordinate, dominated by |N(0,1)|.
    t=iv.exp(-18)/sq(2*iv.pi)
    c2=low-2*(6+R(1)/6)*t
    J=sq((g-st)**2+v)+st*sq(4*t/6**3)
    mu={0:R(1),2:(g*sq(R('.395551'))+sq(v))**2,4:R('.02758'),6:R('.01081'),8:R('.00587'),10:R('.00494')}
    for p in (1,3,5,7,9):mu[p]=sq(mu[p-1]*mu[p+1])
    E=sq((mu[4]/4)+(mu[6]/24)+(mu[8]/576))
    # Difference of the odd trial and u.
    O=sq(mu[6]/36+z*z*mu[2]/4)
    theta0=z**3/(48*R('.98'))
    theta=theta0+4*(sq(mu[10])/120+z*sq(mu[6])/12+z*z*sq(mu[2])/8)
    Etheta=theta0*(1+mu[2]/2+mu[4]/24)
    for j,fac in enumerate((1,1,2,6,24)):
        Etheta+=z*mu[3+j]/(24*R('.98')*fac)
        if j%2==0:Etheta+=2*(mu[5+j]/120+z*z*mu[1+j]/8)/fac
    M=z*z*(1+mu[2])/8+Etheta
    floor=(J*J-st*st*c2)/2+O*J+M
    display('J, C² lower (rounded for display), E, O, theta, M, floor',J,c2,E,O,theta,M,floor)
    return z,J,E,theta,floor
def residual(e,o):
    b=R('.9')/64
    re=sq(64*e*R('1e-9'))+sq(48)*R('.000005126')
    ro=sq(64*o*R('1e-9'))+sq(48)*R('.000006847')
    S=sum(iv.exp(2*b*i) for i in range(48))
    joint=sq(S*(re*re+ro*ro))
    C=[(iv.exp(2*b*i)+iv.exp(-2*b*i))/2 for i in range(48)]
    H=[(iv.exp(2*b*i)-iv.exp(-2*b*i))/2 for i in range(48)]
    def component(r,s):
        best=up(joint)
        for k in range(10,51):
            t=R(k)/10
            a=sum(max(up(x/t),up(y)) for x,y in zip(C,H))
            best=min(best,up(sq(a*(t*r*r+s*s))))
        return best
    return component(re,ro)+R('.001375'),component(ro,re),joint+R('.001375')
@lru_cache(None)
def prices():
    out=[]
    for k in range(20,41):
        c=F(k,10)
        best=F(1,4)/c*F(2,3)**8
        for j in range(300):
            x=F(j+1,200)
            y=(1-F('0.03138')/2)*(1-x+x*x/2)-x**3/6+x**4/24
            assert y>=F(1,4)
            if c*y>=1:continue
            assert j>0
            best=max(best,(y-c*y*y)*F(200,j)**8)
        out.append((R(k)/10,R(best.numerator)/best.denominator))
    return out
def prior(e,o):
    z,J,E,theta,floor=constants()
    p,r,t=residual(R(e),R(o))
    sqsum=min(up(t**2),up(p**2+r**2))
    loss=min(up(c*sqsum+fee*R('.00587')/2) for c,fee in prices())
    linear=min(up(z*p/2+J*r),up(sq((z*z/4+J*J)*sqsum)))
    heat=floor+linear+theta*sq(sqsum)+loss
    first=(E+p)**2/R('2.88')
    display('E err, O err, combined, quad loss, heat, first',p,r,t,loss,heat,first)
    return heat+first
def direction(k):
    lines=json.loads((base/'label/report.json').read_text())['js_lines']
    best=R("+inf")
    for i,(m,b) in lines.items():
        x=R(int(i))/100
        q=iv.exp(-x)
        y=x*(1-q)/((1+q)*iv.log(2/(1+q))-x*q)
        if y>R('5.49') and y<R(m):
            best=min(best,up(R(m)/R('.99996')*(k+R('.9542')*R('.001854586'))+R(b)))
    assert best<R("+inf")
    return best
def price(e,o):
    # Omit original preheat and first Young charges from visible/proof.md.
    others=sum(map(R,('.045009648','.001039667','.000842576','.001792807','.000012643')))
    d=R('.000000104')
    k=(prior(e,o)+others+16*24*d)/12+d*(1+iv.log(2/d))
    I=direction(k)
    display('kappa, upper KL, Q bound (2*JS)',k,I,2*(k+R('.966')*R('.001854586')))
    return k,I
if __name__=='__main__':
    if len(sys.argv)==3:
        print('CONDITIONAL inputs even, odd e-9',sys.argv[1:])
        assert min(R(sys.argv[1]),R(sys.argv[2]))>=0
        k,I=price(*sys.argv[1:])
        print('interval upper',k.b,I.b)
    else:
        assert len(sys.argv)==1
        for e,o in [(0,0),(10,50),(20,100),(50,200),(100,400),(200,800)]:
            print('SENSITIVITY only, even odd in 1e-9:',e,o)
            price(e,o)
