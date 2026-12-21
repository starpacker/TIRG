"""Weighted velocity estimate via the true generator. All costs are for a single signed complex mode."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil,factorial,isqrt

import json
here=Path(__file__).resolve().parent
assert __debug__
def read(name):return json.loads((here.parent/name).read_bytes())
def out(x):
    n=ceil(x*10**15)
    return str(n//10**15)+'.'+str(n%10**15).zfill(15)
def rt(x):
    x=F(x)
    assert x>=0
    return F(1+isqrt(ceil(x*10**60)-1),10**30) if x else F()
def em(x):
    a=1
    for i in range(300,0,-1):a=1+x*a/i
    return 1/a
def tail(j,k):
    # R = int X^4. Both tails are for E[U^j A |v|^2 ; A>k].
    c=F('.453')
    a=1476/c
    force=1476*rt(10000*a)/(10000*c-1476)*em(F('.012')*(10000-a))
    return 202**j*50000**2*(k*em(F('.3')*k-F('95.324'))+F('.81')*force)

def split(j,b0,b4,U):
    if j==0:return b0
    values=[rt(b4*U[2*j])]
    for m,value in U.items():
        if m<=2*j:continue
        # (x^j-z^j)_+^2 <= (2/r)^2 * (1-2/r)^(r-2) x^m / z^(m-2j).
        # Use y=x^j. For m/j not integral use a rational upper on the maximum.
        r=F(m,j)
        q=(r-2)/r
        a,b=r.numerator-2*r.denominator,r.denominator
        scale=10**18
        c=ceil(float(q)**(a/b)*scale)
        while c**b*q.denominator**a<q.numerator**a*scale**b:c+=1
        cost=F(c,scale)*(2/r)**2*value
        # Every proposal below is an exact rational inequality.
        v=(float(rt(b4*cost)/b0)*(float(r)/2-1))**(2/m)
        for i in [max(1,int(100*v)),int(100*v)+1]:
            z=F(i,100)
            values.append(z**j*b0+rt(b4*cost/z**(m-2*j)))
    return min(values)

def estimate(U=None):
    """U may be {order: upper} or [1,muU,muU^2,...]. Integer orders only."""
    stats=read('six_defect/static.json')
    M={k:F(t) for k,t in enumerate(stats['U'])}
    if U is not None:
        for k,v in (U.items() if hasattr(U,'items') else enumerate(U)):
            if v is None:continue
            k=int(k);v=F(str(v))
            assert k>=0 and v>0
            M[k]=min(M.get(k,v),v)
    C=list(map(F,stats['U_curl']))
    V=F('1.188407')
    assert F(read('current_cv/shift.json')['full']['combined']['upper'])<V
    edge=read('hodge/sensor.json')['edge']['flow'][0]
    V4=F(4205)
    assert F(edge['radial'])<V4 and F(edge['weighted_nonzero'])<2010
    shell=read('six_defect/shell.json')
    eta=F('.24386')
    assert '0.2438596609207' in (here.parent/'force_cv/checked.json').read_text(encoding='utf8')
    W=[split(j,V,V4,M) for j in range(4)]
    fees=[]
    mode={k:[] for k in (9,18,45)}
    for j in range(4):
        a=C[j]/4
        if j:a+=j*rt(2*W[j-1]*C[j])+F(j,2)*(F('30.41')+4*(j-1))*W[j-1]
        grid=[]
        for k in range(390,480,5):
            d=1-F('.03058')*rt(k)-F('.0004')*k
            if d<=0:continue
            q=a+F('.008')/(1-d)*tail(j,k)
            grid.append((q,d,k))
        fees.append(out(a))
        for i,n in ((9,6),(18,12),(45,24)):
            t,k=min((q/(1+i*d),k) for q,d,k in grid)
            w0=(rt(F(shell[str(i)]['upper']))+eta)**2/n
            w4=F(2010,2*n)/(1+F('.165')*i)
            direct=split(j,w0,w4,M)
            mode[i].append(dict(upper=out(min(W[j]/n,t/n,direct)),bochner=out(t/n),
                                direct=out(W[j]/n),hodge=out(direct),threshold=k))
    return dict(U={k:out(v) for k,v in M.items()},W=list(map(out,W)),fee=fees,mode=mode)
if __name__=='__main__':
    print(json.dumps(estimate(),indent=2))
