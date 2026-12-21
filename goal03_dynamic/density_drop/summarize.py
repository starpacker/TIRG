"""Summarize stored outward intervals and independently recover the second center."""
import drop as d
from drop import F,q,src,json,prod,Counter,defaultdict,isqrt
unit=10**34 # integer grid of the micro-valued polynomial
T=10**48
def pair(a,b,t=T,n=24):
    assert a<=b
    return [src.s.end(F(a,t),False,n),src.s.end(F(b,t),True,n)]
def price(H,x,y):
    n=len(H)
    w=q.mul(H)*500**n*T
    v=q.orbit(H)*prod(q.q[i]for i in H)*unit**2
    a=min(x*x,y*y) if x*y>0 else 0
    b=max(x*x,y*y)
    r=q.rate(H)
    f=q.S.final(q.dec(H),())*F(500,r) if n<=4 else F()
    c=f.numerator*T
    e=f.denominator*unit
    return Counter(count=1,strict=int(x*y>0),
        vlo=w*a//v,vhi=-((-w*b)//v),hlo=w*a*500//(v*r),hhi=-((-w*b*500)//(v*r)),
        clo=min(c*x,c*y)//e,chi=-((-max(c*x,c*y))//e))
def fmt(row):
    def root(a,b):
        return pair(isqrt(a),1+isqrt(b-1) if b else 0,10**24)
    return dict(rows=row['count'],strict=row['strict'],center=pair(row['clo'],row['chi']),
        variance=pair(row['vlo'],row['vhi']),rms=root(row['vlo'],row['vhi']),
        negative_one_squared=pair(row['hlo'],row['hhi']),negative_one=root(row['hlo'],row['hhi']))
def parse(s):
    assert s.count('.')==1 and len(s.split('.')[1])==40
    return int(s.replace('.',''))
def parse_layer(n):
    rows=d.read_rows(n)
    data={bytes.fromhex(h):(parse(a),parse(b)) for h,a,b in rows}
    assert len(rows)==len(data) and sorted(data,key=lambda h:(len(h),h))==list(data)
    return data
def summarize(data,expected):
    totals=Counter()
    groups=defaultdict(Counter)
    details=defaultdict(lambda:defaultdict(Counter))
    for H,(x,y) in data.items():
        assert x<=y and q.mom(H)==q.zero and q.canon(H)==H and len(H) in (2,3,4,5)
        z=price(H,x,y)
        totals.update(z)
        groups[len(H)].update(z)
        details[len(H)][H.count(q.Z)].update(z)
    rows=fmt(totals)
    l,u=map(F,rows['center'])
    a,b=map(F,expected)
    assert max(a,l)<=min(b,u)
    return dict(total=rows,previous_center=expected,
        max_width=src.s.end(F(max(y-x for x,y in data.values()),unit),True,34),
        by_degree={i:dict(total=fmt(t),by_zero={j:fmt(w)for j,w in sorted(details[i].items())})
                   for i,t in sorted(groups.items())})
def run():
    ref=q.read('density_common/centers')
    data={}
    acc={}
    for n in ('6','7','8','all'):
        rows=parse_layer(n)
        if n=='all':
            assert acc==rows
            val=ref['excluding_old']
        else:
            for h,(x,y)in rows.items():
                a,b=acc.get(h,(0,0))
                acc[h]=a+x,b+y
            val=ref['layers'][n]['excluding_old']
        data[n]=summarize(rows,val)
        print(n,data[n]['total'],file=d.sys.stderr,flush=True)
    return dict(unit='1e-6 for center, rms and negative_one; 1e-12 for squares',
        coefficient_unit='physical',scope='one Poisson transfer to degrees 2..5; old 80 projected sources excluded',
        inputs=data)
if __name__=='__main__':print(json.dumps(run(),indent=1))
