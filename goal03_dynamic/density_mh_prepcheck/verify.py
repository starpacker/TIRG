"""Outward interval certificate for the backward test price. No optimizer is imported."""
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
import json,sys
from mpmath import iv
here=Path(__file__).resolve().parent
iv.dps=48
R=iv.mpf
X=1/(1-iv.exp(-R("1.37")))
def cs(t):return (iv.exp(t)+iv.exp(-t))/2,(iv.exp(t)-iv.exp(-t))/2
C=X*cs(R(".3"))[0]/2
K=X*(iv.exp(R(".3"))-iv.exp(-R("1.37")))
A=iv.sqrt(R("8.548457"))
source=[R(".697628544"),R("3.141107333")]
D55=R(55)/3200
angles={i:cs(R(i)/3200)for i in range(20,56)}
def up(x):
    assert x>=0
    n=int(float(x.b)*10**12)+1
    while not R(n)/10**12>x:n+=1
    return f"{n}e-12"
def erf(x):
    # Integral of exp(-t^2) from 0 to x. Alternating tail decreases beyond term 56.
    assert abs(x)<2
    y=s=x
    for j in range(1,57):
        y=y*(-x*x)/j
        s=s+y/(2*j+1)
    err=abs(y*x*x/57)/115
    return (s+R([-1,1])*err)*(2/iv.sqrt(iv.pi))
def forcing():
    path=here.parents[1]/'goal03r4_next/a_lower/cone/force.tsv'
    b=path.read_bytes().replace(b'\r\n',b'\n')
    assert sha256(b).hexdigest()=='cbc0d5fef790a5927ff9b009e52bece613bb10b5155f57e9304b0e0144dbc83f'
    e={int(k):R(x)/10**60 for k,p,x in [line.split()for line in b.decode().splitlines()[1:]]}
    e[55]=R(0)
    return e
EX=forcing()
def response(j):
    t=(64-j)*D55
    odd=500*K*erf(iv.sqrt(t/2))
    if j<48:
        even=R(1000)
    else:
        d=iv.exp(t/2)
        r=iv.log(d+iv.sqrt(d*d-1))/iv.sqrt(2*t)
        a=iv.sqrt(t/2)
        even=1000*K*(erf(r)-(erf(r-a)+erf(r+a))/2)
    assert min(even,odd)>0
    return even**2/4,odd**2/4
RESP={j:response(j)for j in range(1,64)}
def verify(row):
    u=R(row['u'])/10**8
    q=R(row['q'])/10**8
    z=R(row['anchor'])/10
    assert min(u,q,z)>0
    m=[[R(x)/10**8 for x in v]for v in row['m']]
    cap=row['cap']
    assert len(m)==48 and len(cap)==64
    assert all(len(v)==2 and min(v)>0 for v in m[1:])
    assert all(len(v)==2 and all(type(x)==int and 20<=x<=55 for x in v)for v in cap)
    ga=C*(1+A/u)
    gb=C*(1+z/q)
    const=C*(A*A+A*u)
    beta2=C*(1+q/z)
    tax=[[R(0),R(0)]for _ in range(2)]
    src=[R(0),R(0)]
    price=[R(0),R(0)]
    for j in range(63,-1,-1):
        if j==47:price[0]+=ga
        if j<48:
            for i in (0,1):
                src[i]=max(src[i].b,(price[i]*(1+m[j][i])).b)
            if not j:break
            w=[price[i]*(1+1/m[j][i])for i in (0,1)]
        else:
            w=[price[0]+gb,price[1]]
        nxt=[]
        for i in (0,1):
            a,b=w[i],w[1-i]
            offset=gb if j>=48 and i==0 else R(0)
            k=cap[j][i]
            c,s=angles[k]
            y=a*c+b*s-offset
            assert y>0 and min(a,b)>=0
            # Bound the derivative of -1/(a cosh t+b sinh t-offset)
            if not 2*b**2>=a*(a-offset):
                c,s=angles[55]
            loss=EX[k]*(a*s+b*c)/(32*y*y)
            tax[int(j>=48)][i]+=RESP[j][i]*loss
            nxt.append(y)
        price=nxt
    # Mean term max_m t(1+m)^2 - 1e6 m^2/(4C), m >=0.
    raw=tax[0][0]
    denom=1-4*C*raw/10**6
    assert denom>0
    tax[0][0]=raw/denom
    src_cost=sum(s*v for s,v in zip(source,src))
    const+=src_cost+sum(sum(v)for v in tax)
    return {'anchor_tenths_of_milli':row['anchor'],'constant_micro':up(const),'beta_squared':up(beta2),
            'test_22_5_micro':up(const+R("22.5")**2*beta2),'pre_static_micro':[up(v)for v in tax[0]],
            'post_static_micro':[up(v)for v in tax[1]],'sources_micro':up(src_cost)}
def receipt():
    rows=[verify(row)for row in json.loads((here/'trials.json').read_bytes())]
    assert min(Fraction(v['test_22_5_micro'])for v in rows)<612
    return dict(law='H(.55), original T4 sources, fixed sign per history, mixed sign at film level',
                units='bound in nat = min(1e-6*constant_micro + beta_squared*physical_beta^2) + K*Tstar',
                X=up(X),C=up(C),K=up(K),rows=rows,
                omitted='truth TV, signed trial switch and inherited exceptions, restricted support conversion, label costs')
def corrected(beta2):
    d=json.loads((here/'prices.json').read_bytes())
    assert d==receipt() and Fraction(beta2)>=0
    return min(Fraction(z['constant_micro'])/10**6+Fraction(z['beta_squared'])*Fraction(beta2)for z in d['rows'])
if __name__=='__main__':
    assert __debug__
    out=receipt()
    p=here/'prices.json'
    if p.exists():assert out==json.loads(p.read_bytes())
    elif '--save'in sys.argv:
        with p.open('x')as f:json.dump(out,f,indent=1);f.write('\n')
    for v in out['rows']:print(v['anchor_tenths_of_milli'],v['constant_micro'],v['beta_squared'],v['test_22_5_micro'])
