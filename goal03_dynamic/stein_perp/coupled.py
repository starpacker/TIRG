"""Mixed polynomial tests on the single Stein coupling, no path data."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from math import ceil,prod,log,sqrt
from collections import Counter
from itertools import product
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein_diss'))
from price import exc,R
assert __debug__

def read(n):return json.loads((here.parent/n).read_bytes())
base=read('stein_diss/block.json')
sign=read('stein/signed.json')['bounds']
op=read('stein_op/checked.json')['order']
delta=F('.15')
ball={i:9*sum(x*x for x in i) for i in product(range(-3,4),repeat=3) if 0<sum(x*x for x in i)<=9}
mass=F('2.974')
offset=F('.824')
order=range(2,29,2)

def up(x,p=2):
    x=F(x)
    assert x>=0
    if not x:return F()
    t=10**22
    k=ceil(float(x)**(1/p)*t)
    while k**p*x.denominator<x.numerator*t**p:k+=max(1,k//10**14)
    return F(k,t)

def trim(x):
    return F(ceil(x*10**21),10**21)

def show(x):
    y=ceil(x*10**15)
    return str(y//10**15)+'.'+str(y%10**15).zfill(15)


def quartic():
    # 65 (r²+18r/13−7/5)² + A r²−2r+23/5
    u=F(18,13);v=-F(7,5)
    a=-48-65*(u*u+2*v)
    b=-254-130*u*v
    c=132-65*v*v
    assert 130*u==180 and a>0 and b*b<4*a*c
    def check(r):
        t=r*r-r
        P=r*r*t*(F('1.2')+t)-4*(F('.3')+t)*(r-1)-F('.48')*(r-1)**4*(F('.3')+t)
        return 125*P==(r-1)**2*(65*(r*r+u*r+v)**2+a*r*r+b*r+c)
    assert all(check(i) for i in range(-3,4))
    t=sum(F(2,i*3**i) for i in range(1,31,2))
    assert F('0.693147180559')<t<t+F(9,4*31*3**31)<F('0.693147180560')


@cache
def conv(k):
    v=F()
    for x in sorted(set(tuple(sorted(map(abs,i))) for i in ball)):
        s=F()
        for i,I in ball.items():
            j=tuple(a-b for a,b in zip(x,i))
            if j not in ball:continue
            d=1 if tuple(a-b for a,b in zip(i,j)) in ball else 2
            s+=ball[x]/((I-k)*(ball[j]-k)*d)
        v=max(v,s)
    return up(v)


def noise(p):
    z=sign[str(p)]
    return F(z['HS'])**2+(p-2)*min(F(z['op']),F(op[str(p)]['op']))**2


def logs(x):
    # Atanh series on [1,2]. Bracket log(2) and round the mantissa up.
    assert x>0
    e=x.numerator.bit_length()-x.denominator.bit_length()
    if x<F(2)**e:e-=1
    v=F(ceil(x*10**12/F(2)**e),10**12)
    assert 1<=v<=2
    z=(v-1)/(v+1)
    s=2*sum(z**j/j for j in range(1,31,2))+2*z**31/(31*(1-z*z))
    return trim(s)+e*F('0.693147180560' if e>=0 else '0.693147180559')

@cache
def mgf(h):
    Q=[mass]+[mass+t for t in ball.values()]
    assert 0<2*h<mass
    return trim(offset**2*h/(1-2*h/mass)+logs(prod(q/(q-2*h) for q in Q))/2)


def radial(q):
    # Extend the same angular transfer to higher q, using the independent
    # Gaussian HS and op bounds and all-polynomial stationarity.
    best=None
    for h in range(56,73):
        H=F(h,4)
        for i in (4,6,8):
            beta=F(i,20)
            c=1-F('.03058')*H-F('.0486')/(1-beta)
            C=noise(q)+F('.1944')*exc(q,H)/beta
            for n in range(40,96,2):
                eta=F(n,100)
                lam=c+(1-eta)/81-(H/50)**2/(1-eta)
                if lam<=0:continue
                x=((q-1)*R+up(((q-1)*R)**2+4*q*(q-2)*eta*C))/(2*q*eta)
                v=trim(x**(q-2)*(2*C+R*x)/(q*lam*9))
                item=v,H,beta,eta
                if best is None or item<best:best=item
    return best


def prepare():
    t={int(p):F(v['0']['upper'])/9 for p,v in base.items()}
    extra={}
    for p in (16,18,22,28):
        val,H,beta,e=radial(p)
        t[p]=val
        extra[p]=dict(R=show(val),H=str(H),beta=str(beta),eta=str(e))
    return t,extra


def candidates(p,axis):
    # Return lower coefficients on s² and w² after allowing T>=9 w².
    alpha=F(1,24) if axis=='radial' else F('.02')
    for l in range(49,67):
        H=F(l,4)
        h=H/50
        for beta in [F(i,20) for i in (1,2,3,4,5,6,7,8)]:
            c=1-F('.09')**2/(4*alpha*(1-beta))
            C=noise(p)+F('.18')**2*exc(p,H)/(4*alpha*beta)
            for k in map(F,[0,3,4,5,6,'6.25','6.5','6.75']):
                z=conv(k)
                t=c-h*z
                if t<=0:continue
                if axis=='radial':
                    for nu in map(F,['.3','.45','.6','.8','1','1.25','1.5','2','3']):
                        if t<h*h/nu:continue
                        yield 1-nu,nu+h*z*k+9*(t-h*h/nu),C,(H,beta,k,nu)
                else:
                    yield F(1)+h*z*k+9*t,F(0),C,(H,beta,k)


def envelope(p,j,prices):
    # E[(s^p r^(j-1) (1-r))^(q/p)] with r=w²/s².
    data=[]
    for q,Rq in prices.items():
        if q<=p:continue
        a=q*(j-1)-p
        t=F(a,a+q)
        cap=up(t**a*(1-t)**q,p)*Rq
        r=F(q,p)
        for h in map(F,['.5','.65','.8','.9','1','1.1','1.2','1.3']):
            data.append((h,r,cap,mgf(h)))
    return data


def select(p,j,y,rad,perp,ent):
    # Float only to choose candidates; actual upper certificates are exact.
    a=1-2/p
    f=2*j/p
    def tbl(rows):
        return [(float(A),float(B),float(C),row) for row in rows for A,B,C,_ in (row,)]
    L,U=tbl(rad),tbl(perp)
    H=[(float(h),float(r),log(float(c)),float(g),z) for z in ent for h,r,c,g in [z]]
    Y=float(y)
    def choice(t):
        x=t*Y
        l=max(L,key=lambda v:v[0]+v[1]*t-v[2]*x**(a-1))
        u=max(U,key=lambda v:v[0]-v[2]*Y**(1-f)*x**(f-2/p-1))
        m=Y-x
        t0,g=min((m/h*max(r/(r-1),G+(c-r*log(m))/(r-1)),z) for h,r,c,G,z in H)
        value=(1-f)*(l[0]*x+l[1]*x*t-l[2]*x**a-float(R)*x**(1-1/p))+f*(
            u[0]*x-u[2]*Y**(1-f)*x**(f-2/p)-.15*t0)
        return value,l[3],u[3],g
    if choice(.999999)[0]<=0:return None
    lo=0.;hi=.999999
    for _ in range(26):
        m=(lo+hi)/2
        if choice(m)[0]>0:hi=m
        else:lo=m
    coef=F(ceil(hi*10**6)+1,10**6)
    if coef>=1:return None
    return coef,choice(float(coef))[1:]


def certify(p,j,y,rad,perp,cap):
    test=select(p,j,y,rad,perp,cap)
    if test is None:return y,dict(trivial=True)
    ratio,((a,b,C,par),(u,_,D,var),(h,r,Q,g))=test
    x=ratio*y
    m=y-x
    assert 0<x<y
    term=m/h*max(r/(r-1),g+(logs(Q)+r*logs(1/m))/(r-1))
    # Q/m^r requires -log(m), bounded by log(1/m).
    f=F(2*j,p)
    lhs=(1-f)*(a*x+b*x*ratio)+f*u*x
    rhs=(1-f)*(C*up(x**(p-2),p)+R*up(x**(p-1),p))+f*(
        D*up(y**(p-2*j)*x**(2*j-2),p)+delta*term)
    assert lhs>rhs,(p,j,float(lhs-rhs),float(x))
    return trim(x),dict(ratio=str(ratio),radial=list(map(str,par)),nonzero=list(map(str,var)),
                         q=int(p*r),h=str(h),value=show(x))


def run():
    quartic()
    prices,extra=prepare()
    result={}
    for p in range(4,15,2):
        rad=list(candidates(p,'radial'))
        perp=list(candidates(p,'perp'))
        y=prices[p]
        details={}
        for j in range(2,p//2+1):
            y,r=certify(p,j,y,rad,perp,envelope(p,j,prices))
            details[j]=r
        result[p]=dict(old=show(up(prices[p],p)),new=show(up(y,p)),steps=details)
    return dict(bounds=result,extended=extra)

if __name__=='__main__':print(json.dumps(run(),indent=1))
