"""Rational scalar envelope for rare.h."""
from fractions import Fraction as F
from math import isqrt,factorial
import json,sys
from pathlib import Path
here=Path(__file__).resolve().parent
def getroot(z,p=2):
    a=10**16
    n=int(z*a**p)
    v=isqrt(n) if p==2 else isqrt(isqrt(n))
    assert p in (2,4) and v**p<=n<(v+1)**p
    return F(1+v,a)
def fmt(v,n=14):
    i=-(-v.numerator*10**n//v.denominator)
    return str(i//10**n)+'.'+str(i%10**n).zfill(n)
h=F('.001');l=F('1.858');B=F('.246');C=F('12.99');Z2=F('816.942')
t=F('.084');c=F('3.331');u=F('11.75');a=F('11.10');b=F('5.21');z0=F('.022361')
def fee(X,Y,Q,Z):
    d=h*(Q+c*X**3/6)
    e=h*(Z+c**2*X**3/6)
    s=X+e
    def n4(y,v):return getroot(y**4+6*v*y*y+3*v*v,4)
    U=n4(s,B);Z4=n4(e,B);V=n4(Z+82*c*d,Z2)
    parts=[
      F('.4')*z0*(4*l+u*X*X/2),F('.192')*Y,
      (b*e**3+12*B*d+t*c*(3*X*(e*e+B)+2*e*(e*e+3*B)))/12,
      h*h*(82*l*Q+6724*c*X**3/6)/2,
      h*82*c*(e*(s*s+s*X+X*X)+3*B*s+t*X**3)/12,
      h*(b*(Z*e*(X+s)+Q*B+82*c*d*(s*s+B))+8*C*s+t*c*X*X*Z)/4,
      h*(u*((s*s+B)*c*(s**3+3*B*s)+c*X**5+6*B*s*(s*s+B))+24*h*h*4*7009*s)/24,
      z0*(h/2*(6724+41*(u+a)*U**2+u*U*V+F(5,12)*a*u*(s+F('.888'))**4)
          +u*Z4**2/4+a*t*U*Z4/2)]
    return sum(parts)
def constants():
    assert c**4>123 and a*a>123 and u*u>138 and b*b>16+c*c
    assert 105*B**4<F('.888')**8 and z0*z0>h/2 and t>h*(82+l)
    axis=h/2*82**2*((1-h*82)**2-1)
    assert axis**2<F('.192')**2*(1+24*axis**2)
    return fmt(getroot(axis**2/(1+24*axis**2)))
def cap(c0,d0,qcut,scale=200):
    global c,b
    c=F(c0);b=F(d0)
    assert c**4>(F('42.51') if not qcut else 123) and b*b>16+c*c
    # W <= exp(.54 - (X?-3.6)^2/24)
    e=F('.54')
    e0=sum(e**i/factorial(i)for i in range(20))+2*e**20/factorial(20)
    def line(i):
        lo=F(i,scale);hi=lo+F(1,scale)
        gap=max(0,F('3.6')-hi**2,lo**2-F('3.6'))
        t=gap*gap/24
        weight=e0/sum(F(t)**j/factorial(j)for j in range(11))
        q=min(82*hi,qcut) if qcut else 82*hi
        a=fee(hi,hi,q,c*q)+F('.00001')
        power=weight**5*a**6
        return power,i
    v,i=max(line(k)for k in range(6*scale))
    # X>=6: nonnegative growth order <=15 before the 6/5 power.
    assert F(18)+F('.6')*36<F(6**4,6)
    low=0;high=20*10**10
    assert v<F(20)**5
    while high-low>1:
        mid=(low+high)//2
        if F(mid,10**10)**5>=v:high=mid
        else:low=mid
    return dict(c=str(c),d=str(b),qcut=qcut,step=str(F(1,scale)),start=str(F(i,scale)),cap=fmt(F(high,10**10)+F('1e-8')))
def result():
    import quartic
    d=quartic.direct()
    d['upper']=fmt(d['upper'])
    x=constants()
    full=cap('2.554','4.75',None)
    old=cap('3.331','5.21',150)
    assert F(full['cap'])<F('9.5') and F(old['cap'])<F('11.5')
    return json.loads(json.dumps(dict(axis=x,quartic=d,full=full,old=old)))
if __name__=='__main__':
    data=result()
    print(data)
    path=here/'cap.json'
    if '--write'in sys.argv:
        with path.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(path.read_bytes())==data
