"""Coefficient extraction from the archived Hodge-force certificates, no sample inputs."""
from pathlib import Path
from math import ceil
from fractions import Fraction as F
import json
here=Path(__file__).resolve().parent
def load(key):return json.loads((here.parent/key).with_suffix('.json').read_text())
assert __debug__
def fmt(x):
    a=ceil(x*10**18)
    return f'{a//10**18}.{a%10**18:018d}'
def root(x,k):
    h=10**25
    n=ceil(x*h**k)
    lo=0;hi=1<<((n.bit_length()+k-1)//k)
    while hi-lo>1:
        v=(lo+hi)//2
        if v**k>=n:hi=v
        else:lo=v
    assert hi**k>=n
    return F(hi,h)
def power(x,z):
    z=F(z)
    return root(x**z.numerator,z.denominator)
def support(p):
    d=load('tilted/mixed')[str(p)]
    planes=[(1/F(d['s'])**p,F()),(F(),1/F(d['steps']['1']['gradient']))]
    for tbl in [load('tilted/checked')[str(p)]['rows'],load('strong_angular/supports')[str(p)]]:
        planes.extend((1/F(x),1/F(y)) for *_,x,y in tbl)
    target=F(1,10)
    opts=[]
    for i,(a,b) in enumerate(planes):
        for j,(c,d) in enumerate(planes):
            det=a*d-b*c
            if not det:continue
            l,r=(target*d-c)/det,(a-b*target)/det
            if min(l,r)<0:continue
            assert l*a+r*c==target and l*b+r*d==1
            opts.append((l+r,i,j,l,r))
    return min(opts)
def run():
    W=load('force_cv/costs')
    u=load('force_cv/checked')
    assert F(W['shift'])==F('.1')
    old={F(k):F(v['cost']) for k,v in W['bounds'].items()}
    low,high=F(24,5),F(120,19)
    t=(6-low)/(high-low)
    base={p:support(p) for p in (4,6,8)}
    # Original code rounded the interpolated cost up. For extraction a lower
    # denominator is safe. The exact geometric product is used below.
    total=F(u['comparison'])
    detail={}
    for name,j,p in [('1',1,F(4)),('2',2,low),('3,0',3,F(6)),('3,1',3,high),('4,0',4,F(8))]:
        lo=int(p)//2*2
        w=(p-lo)/2
        z=F(j)/p
        num=power(base[lo][0],(1-w)*z)
        if w:num*=power(base[lo+2][0],w*z)
        ratio=num*(power(1/old[low],(1-t)*z)*power(1/old[high],t*z)
                   if p==6 else power(1/old[p],z))
        cost=F(fmt(F(u[name]['cost'])*ratio))
        detail[name]=dict(power=str(p),homogeneous_exponent=str(z),ratio=fmt(ratio),upper=fmt(cost))
        total+=cost
    assert total<F(u['norm_upper'])
    return dict(planes={p:list(map(str,v)) for p,v in base.items()},
                gaussian=u['comparison'],terms=detail,norm_upper=fmt(total),squared_upper=fmt(total**2))
if __name__=='__main__':print(json.dumps(run(),indent=1))
