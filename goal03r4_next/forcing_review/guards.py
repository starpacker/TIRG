"""Conditional arithmetic guard of all eleven columns from their archived peaks."""
from receipt import source,cols
from rounding import D,Ball,root
from coeff import K,names
from fractions import Fraction as F
from math import factorial
import json
peaks=list(map(D,('1.226','.14','1.203','.172','.048','1.205','.211','.069','.029','.00036','.000000172')))
charges=list(map(D,['1e-7']*5+['1e-6']*4+['1e-11','1e-14']))
orders=((2,0),(0,2),(4,0),(2,2),(0,4),(6,0),(4,2),(2,4),(0,6))
def power(x,j):
    result=D(1)
    for _ in range(j):result*=x
    return result
def assess(lo,rho,left,tau):
    Tlo=lo*lo+left*left
    Thi=rho*rho+tau*tau
    if Tlo>128:return [D(0)]*12
    T=min(Thi,max(D('3.6'),Tlo))
    # R = W^(1/6). All operations before division are short exact decimals.
    R=D(9216)/(D(9216)-D('7.2')*T+T*T)
    for _ in range(6):R*=R
    W=power(R,6)
    rr=rho*rho;cc=rho*rr
    t=Ball(tau,D('2e-15')*tau)
    r=Ball(rr,D('3e-14')*rr)
    s=Ball(12*cc,D('1.2e-12')*cc)
    y=Ball(125*rr*rr,D('2.5e-11')*rr*rr)
    u=Ball(D('2.5')*cc,D('3e-13')*cc)
    d=Ball(D('.00436')*rr,D('1e-14')*rr)
    l=Ball(D('.03133')*rr,D('1e-14')*rr)
    a,L,z,d0=[Ball(v,'5e-15') for v in ['.008755','.16801','.03138','.000768']]
    offset=Ball('.0063','3e-14')
    f=u+t*((l+L)+a*t*t)
    wt=Ball('.3','1e-16')*(t*t+r)+(y+4*t*s+6*r*t*t+t*t*t*t)/24
    err=2*wt.e+D('1e-13')
    # Weighted residual comparison. The sixth-power peaks give R * |f_float|^4 <= 27.
    def terms(v):
        E=1+(Ball('.5')*(v*v+z)+(v*v*v*v+6*z*v*v+3*z*z)/24+d+offset+d0*t*t)
        O=v*(1+z/2)+v*v*v/6
        return E,O
    assert all(a.h<D('1e38') for a in terms(f))
    E,O=terms(Ball(min(f.m,root(root(27/R))+f.e),f.e))
    de=R*E.e;do=R*O.e
    xe=D('1.04')+de;xo=D('.56')+do
    fees=[]
    for i,(n,m) in enumerate(orders):
        g=n*de*power(xe,n-1)*power(xo,m) if n else 0
        g+=m*do*power(xe,n)*power(xo,m-1) if m else 0
        fee=g*power(R,6-n-m)+err*D('1.0001')*peaks[i]+D('1e-32')
        fees.append(fee)
    # The clipped force map is a projection. Its ideal squared weighted norm is <= .55/96.
    dq=D('2e-15')*rr+D('1e-15')
    bmax=D('.00574')
    mx=min(peaks[9]*D('1.0001'),W*bmax)
    fees.append(W*dq+err*mx+D('1e-32'))
    mx2=min(peaks[10]*D('1.0001'),W*bmax*bmax)
    fees.append(W*dq*(2*bmax+dq)+err*mx2+D('1e-32'))
    return fees+[wt.e]
def run():
    assert __debug__
    rows=[json.loads(x) for x in (source/'moments.jsonl').read_text().splitlines()]
    assert len(rows)==256 and all(max(D(v['peak'][j]) for v in rows)<h for j,h in enumerate(peaks))
    assert D('1.04')**6>peaks[5]*D('1.0001') and D('.56')**6>peaks[8]*D('1.0001')
    stack=[(D(0),D(12),D(0),D(12),0)]
    maxima=[D(0)]*12
    count=0
    while stack:
        a,b,c,d,n=stack.pop()
        errs=assess(a,b,c,d)
        if all(v<D('.8')*w for v,w in zip(errs,charges)) and errs[-1]<D('1e-6'):
            maxima=list(map(max,maxima,errs))
            count+=1
        else:
            assert n<8,(a,b,c,d,errs)
            h=(a+b)/2;g=(c+d)/2
            for left,right in [(a,h),(h,b)]:
                for low,high in [(c,g),(g,d)]:stack.append((left,right,low,high,n+1))
    print('accepted boxes and max log-weight absolute error',count,float(maxima[-1]))
    for col,guard,err in zip(cols,charges,maxima):print(col,guard,format(float(err),'.11g'),format(float(err/guard),'.7g'))
    m=F(1)
    for i in names:
        q=K[i]+F('1.6')
        m*=q/(q-F('1.5'))
    a=sum(F(96)**k/factorial(k) for k in range(240))
    prob2=2**48*m/(a*a)
    print('union allowance for T>128',float(prob2)**.5)
    assert prob2<F('1e-30')**2
if __name__=='__main__':run()
