"""Apply the signed inverse to the selected ninth and tenth ranks."""
from columns import *
from math import ceil
from decimal import Decimal
def fmt(x):
    return str(Decimal(ceil(x*10**22)).scaleb(-22))
def root(x):
    assert x>=0
    return F(isqrt((x.numerator*10**60-1)//x.denominator)+1,10**30)if x else F()
def powers():
    raw=s.read('density_signed_check/bound18')
    # One array per f; fold all buckets directly, and kernels before division by rates.
    depth=160000000
    gamma=F(depth,(1<<53)-depth)
    table={}
    for m in (9,10):
        t=[F() for _ in range(46)]
        for f in range(3,8):
            z=s.read(f'density_spectrum/spec18_{f}')
            assert all(len(u)==46 for u in z)
            t=[v+(F(a) if m==10 else F(b)+2*F(c)+F(d)) for v,a,b,c,d in zip(t,*z,strict=True)]
        r=raw['bounds'][str(m)]
        err=F(r['signless'])*gamma
        lam=[F(m*1487+9000*l,500)for l in range(len(t))]
        assert abs(sum(a/b for a,b in zip(t,lam))-F(r['square']))<=err+F(r['square_error'])
        assert sum(-a/b for a,b in zip(t,lam) if a<0)<=err
        table[m]=(t,lam,err)
    return table
def bills():
    cols=s.read('density_spectrum/columns')
    assert F(cols['alpha'])==alpha
    covered={(m,F(r,500)):F(v,cols['grid'])for m,r,v in cols['bins']}
    out={}
    for m,(t,lam,e)in powers().items():
        size=cols['size'][m-9]
        ds=[x-144+(x*alpha if x>144 else 0)for x in lam]
        neg=sum(a/b for a,b in zip(t,ds) if b<0)
        pos=sum(a/b for a,b in zip(t,ds) if b>0)
        diff=e*max(x/abs(d) for x,d in zip(lam,ds))
        low_miss=sum(abs(a-covered.get((m,x),0))/x for a,x in zip(t,lam)if x<144)
        high_excess=sum(max(0,covered.get((m,x),0)-a)/x for a,x in zip(t,lam)if x>144)
        assert low_miss+high_excess<=e+F(size,cols['grid'])
        out[m]=[neg,pos,diff]
    return out
def solve(space,propose=False):
    c=s.read('density_spectrum/columns')
    vec=c['vectors']
    assert all(len(z)==s.ncol for z in vec)
    tests=s.propose(space,vec)if propose else s.read('density_spectrum/answer')
    if propose:return tests
    out=bills()
    y=s.exact_mv(space,tests)
    assert len(y)==2
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    assert floor>F(1,8192)
    sol={}
    for sizes in ((9,),(10,),(9,10)):
        def add(items):return [sum(row)for row in zip(*(items[j-9]for j in sizes))]
        x,z,v=map(add,[tests,y,vec])
        neg,pos,dr=[sum(a)for a in zip(*(out[j]for j in sizes))]
        size=sum(c['size'][j-9]for j in sizes)
        q=F(sum(a*b for a,b in zip(x,z)),s.X**2*Q)
        trunc=root(F(s.meta['entries']))*root(pos-neg+dr)/Q+root(F(s.meta['norm2']))*root(F(size))/(P*Q)
        residual=root(F(sum((a*s.X-b*P)**2 for a,b in zip(v,z)),(P*Q*s.X)**2))
        radius=(residual+trunc)/root(floor-F(1,10**20))
        assert radius**2*floor>=(residual+trunc)**2
        inv=(root(q)+radius)**2
        cost=pos+neg+dr+inv
        sol[str(sum(sizes))]=dict(neg=fmt(neg),pos=fmt(pos),roundoff=fmt(dr),inverse=fmt(inv),
            metric_error=fmt(trunc),solve_error=fmt(residual),radius=fmt(radius),trial_quad=fmt(q),net=fmt(cost))
    return sol
if __name__=='__main__':print(json.dumps(solve(Path(sys.argv[1]),'--solve'in sys.argv),separators=(',',':')))
