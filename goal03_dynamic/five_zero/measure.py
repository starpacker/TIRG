"""Certified signed and absolute aggregate kernel masses. See PROOF.md."""
from kernel import *
from math import factorial,comb
import json
N=32
scale=10**39
den=scale**3
err=F(1,10**32)
assert 243*F(5**85,factorial(85))<F(1,scale)
assert 4*F(11,10)**33/factorial(33)<err/2
def down(x):return int((x*scale)//1)

@cache
def exp0(t):
    assert -5*D<=t<=0
    p=F(1)
    for i in range(84,0,-1):p=1+p*F(t,i*D)
    return down(p)

@cache
def shape(b):
    assert abs(b)*10<=11*D
    p=[F(1)]
    for i in range(1,N+1):p.append(p[-1]*F(b,i*D))
    return [down(sum(p[i]*F(comb(j,i),comb(N,i)) for i in range(j+1))) for j in range(N+1)]

def bern(row):
    a=[0]*(N+1)
    e=0
    for (t,b),v in row.items():
        if not v:continue
        c=down(v)*exp0(t)
        for i,g in enumerate(shape(b)):a[i]+=c*g
        e+=abs(v.numerator)//v.denominator+2
    return a,err*e

def variation(a,depth=0):
    if min(a)>=0 or max(a)<=0 or depth==33:
        return abs(sum(a)),sum(map(abs,a))
    l=[];r=[]
    for i in range(N+1):
        l.append(a[0]<<(N-i));r.append(a[-1]<<(N-i))
        a=[x+y for x,y in zip(a,a[1:])]
    x=variation(l,depth+1);y=variation(r[::-1],depth+1)
    return tuple(F(b+c,2**(N+1)) for b,c in zip(x,y))

def price(p):
    a,e=bern(p)
    lo,up=variation(a)
    d=den*(N+1)
    m=F(sum(a),d)
    assert F(up-lo,d)+2*e<F('1e-18')
    return m-e,m+e,max(F(),F(lo,d)-e),F(up,d)+e

def preparation(row):
    # x=-1+u, u in (-infinity,1]. Integrate each exponential exactly.
    a=0
    e=F()
    for (t,b),v in row.items():
        assert b>0
        c=v*F(D,b)
        a+=down(c)*exp0(t+b)
        e+=(2*abs(c)+1)/scale
    m=F(a,scale**2)
    return m-e,m+e

def fee(label,j):
    # h integral_0^x n(y) E(y) dy. n counts moving legs.
    t=0
    p=Counter()
    for l in range(j+1):
        early=[q(k) for k,r in label if 0<=r<=l]
        R=sum(early)
        f=F(1000*len(early),R)
        p[-t,0]+=f
        if l==j:
            p[-t,-R]-=f
        else:
            t+=R
            p[-t,0]-=f
    return {k:v for k,v in p.items() if v},(-t,-R)

def fmt(x,up=False):
    p=10**21
    a=-((-x*p)//1) if up else (x*p)//1
    t=str(abs(a)).zfill(22)
    return ('-' if a<0 else '')+t[:-21]+'.'+t[-21:]
def interval(y):return [fmt(y[0]),fmt(y[1],True)]
def mass(y):return dict(signed=interval(y),variation=interval(y[2:]))
def addall(y):return tuple(map(sum,zip(*y)))
def absolute(x):
    lo,hi=x
    return lo,hi,max(lo,-hi,0),max(-lo,hi)
def packed(k):
    return [list(p) for p,t in k]
def run():
    data,raw=table()
    cells=defaultdict(list)
    rev=defaultdict(list)
    pre={}
    endpoint=defaultdict(Counter)
    for (j,label),p in data.items():
        z=opposites(label)
        if j<0:
            pre[label]=preparation(p)
            continue
        cells[j,z].append(price(p))
        f,(t,b)=fee(label,j)
        add(endpoint[collapsed(label)],p,1,t,b)
        rev[z].append(price(mul(p,f)))
    assert set(pre)==set(endpoint)
    details=[]
    stat=defaultdict(list)
    for k in sorted(pre):
        p=pre[k]
        e=price(endpoint[k])[:2]
        c=addall([p,e])
        z=opposites(k)
        details.append(dict(legs=packed(k),opposites=z,preparation=interval(p),
                     endpoint=interval(e),combined=interval(c)))
        stat[z].append(absolute(c))
    def summary(zset):
        use=lambda d:[a for z in zset for a in d[z]]
        d=[a for (j,z),vals in cells.items() if z in zset for a in vals]
        return dict(count=len(d),kernel=mass(addall(d)),drift_before_regrouping=mass(addall(use(rev))),
                    static_count=len(use(stat)),static=mass(addall(use(stat))))
    return dict(ordered_pair_counts=[2*len(pairs(k)) for k in legs],
                detuning=sorted({d for k in legs for p,r,d in pairs(k)}),
                unordered_terms_with_preparation=raw,degree=N,groups=len(data),
                total=summary(range(3)),by_opposites={z:summary([z]) for z in range(3)},
                cells=[dict(j=j,opposites=z,count=len(vals),**mass(addall(vals)))
                       for (j,z),vals in sorted(cells.items())],
                static_details=details,new_draws=0,gate_D=False,reopen=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
