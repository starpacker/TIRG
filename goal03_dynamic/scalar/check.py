"""Joint upper bounds for the centered zero leg and the isolated ten-leg cut."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,comb,factorial,prod
from itertools import product
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.edge_review.check import pi,rt,out
from goal03_dynamic.zero_static.check import inputs
from goal03_dynamic.coupling.products import area,UNIT
J,B,_,u0=inputs()
q0=F('2.974')
n=(1,6,12,24)
K=(0,9,18,45)
q=[q0+k for k in K]
d=json.loads((here.parent/'weighted/moments.json').read_bytes())['costs']
R={int(k):v**int(k) for k,v in json.loads((here.parent/'ten/radii.json').read_bytes(),parse_float=F)['W'].items()}
R[4]=F(d['field']['4'])
R[2]=u0**2+B/min(J)
H={p:F(d['gradient'][str(p)]) for p in [4,6,8]}
Js=json.loads((here.parent/'t228/checked.json').read_bytes())['sharp_displacement']['shell_prices']
assert min(J)==min(map(F,Js.values()))
H[2]=B*max(int(k)/F(j) for k,j in Js.items())
assert R[4]<F('.0101')
unit=10**15
def ceilq(x):
    return F(ceil(unit*x),unit)
@lru_cache(None)
def up(x,p):
    x,p=F(x),F(p)
    assert x>=0 and p>=0
    if min(x,p)==0:return F(1 if p==0 else 0)
    a,b=p.numerator,p.denominator
    assert b<=10000
    # Floating point is only a trial. The integer test certifies the upper side.
    t=ceil(float(x)**float(p)*unit)
    while t**b*x.denominator**a<x.numerator**a*unit**b:
        t+=max(1,t//10**14)
    return F(t,unit)
def ip(t):
    return t.numerator//t.denominator
@lru_cache(None)
def rad(s):
    s=F(s)
    if s in R:return R[s]
    a=2*(ip(s)//2)
    return up(R[a],(a+2-s)/2)*up(R[a+2],(s-a)/2)
@lru_cache(None)
def gr(s):
    s=F(s)
    if s in H:return H[s]
    a=2*(ip(s)//2)
    if s>8:
        return min(81*rad(s),up(H[8],(14-s)/6)*up(81*R[14],(s-8)/6))
    return up(H[a],(a+2-s)/2)*up(H[a+2],(s-a)/2)
@lru_cache(None)
def moment(i,p):
    if p==0:return F(1)
    if i==0:
        g=prod(range(1,p,2)) if p%2==0 else rt(F(2)/F('3.14159'))*prod(range(2,p,2))
    else:
        g=factorial(p//2) if p%2==0 else prod(range(1,p+1,2))*rt(pi)/2**((p+1)//2)
    return g*rt(1/q[i]**p)
@lru_cache(None)
def gauss(t,recip):
    if not any(t):return F(1)
    assert recip>0
    price=1
    for i,k in enumerate(t):
        if not k:continue
        x=F(k)/recip
        a=ip(x)
        price*=up(moment(i,a),(1+a-x)*recip)*up(moment(i,a+1),(x-a)*recip)
    return price
@lru_cache(None)
def displacement(w,r):
    m=sum(w)
    if not m:return F(1)
    u=w[0];v=m-u
    if not v:return up((u0*u0 if r==2 else rad(r)),F(m)/r)
    orient=prod(up(F(2,n[i]),w[i]*min(F(1,2),F(m)/(v*r))) for i in [1,2,3])
    for i in [1,2,3]:
        if w[i]*r>=2*m:orient=min(orient,up(F(2,n[i]),F(m)/r))
    group=orient*up(F(1,2),F(v,2))
    split=prod(up(F(i,v),F(i,2)) for i in w[1:])
    result=[]
    for a in [F(0),min(F(v),F(2*m)/r)]:
        A=prod(up(F(1,K[i]),a*w[i]/(2*v)) for i in (1,2,3))
        if m>a:
            A*=up((v-a)/(m-a),(v-a)/2)*up(F(u)/(m-a),F(u,2))
        result.append(A*up(gr(r),a/2)*up(rad(r),F(m)/r-a/2))
    return ceilq(group*split*min(result))
def bound(t,p):
    outp=0
    for w in product(*(range(k+1) for k in t)):
        tail=tuple(i-j for i,j in zip(t,w))
        b=prod(comb(i,j) for i,j in zip(t,w))
        m=sum(w)
        candidates=[]
        for r in [F(i) for i in range(2,15)]+[m*p]:
            if r<2 or r>14:continue
            rec=1/p-F(m)/r
            if rec<0 or rec==0 and any(tail):continue
            candidates.append(displacement(w,r)*gauss(tail,rec))
        outp+=b*min(candidates)
    return ceilq(outp)
def binomial(x):
    y=F(1)
    for i in range(ip(x)+1):
        if i:y*=F(x-i+1)/i
        yield F(i),y
    if ip(x)<x:yield x,F(1)
def direct(t,p):
    outp=0
    for data in product(*(list(binomial(k*p)) for k in t)):
        w=tuple(v for v,_ in data)
        tail=tuple(i*p-j for i,j in zip(t,w))
        b=prod(v for _,v in data)
        m=sum(w)
        candidates=[]
        for r in [F(i) for i in range(2,15)]+[m]:
            if r<2 or r>14:continue
            rec=1-F(m)/r
            if rec<0 or rec==0 and any(tail):continue
            candidates.append(displacement(w,r)*gauss(tail,rec))
        outp+=b*min(candidates)
    return up(outp,1/p)
def run():
    early=(0,0,2,1)
    late=(6,1,0,0)
    rows=[]
    for j in range(6,15):
        x=F(j,3)
        y=F(j,j-3)
        a=min(bound(early,x),direct(early,x))
        b=min(bound(late,y),direct(late,y))
        rows.append(dict(p=str(x),r=str(y),early=out(a),late=out(b),moment=out(a*b),cost=out(a*b*area()*UNIT)))
    return dict(centred={i:out(direct((1,0,0,0),F(i))) for i in range(6,15,2)},
        W2_upper=out(u0),rows=rows,best=min(rows,key=lambda row:F(row['cost'])))
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
