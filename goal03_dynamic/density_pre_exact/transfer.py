"""Deterministic error transport from pre-D coefficients to the marked gradient."""
from fractions import Fraction as F
from math import comb,factorial as fac,isqrt
from collections import defaultdict
from times import g,here,enc
import json,sys

GRID=10**35
def up(x):
    x=F(x)
    assert x>=0
    v=isqrt((x.numerator*GRID**2)//x.denominator)
    return F(v+int(v*v*x.denominator<x.numerator*GRID**2),GRID)

def force():
    # Common integer denominator for all Gaussian covariances.
    v={k:500*g.L//g.q[j] for k,j in zip(g.X,g.K)}
    c=defaultdict(int)
    quad=0
    add=lambda a,b:tuple(i+j for i,j in zip(a,b))
    for i,a in v.items():
        for j,b in v.items():
            k=add(i,j)
            c[k]+=a*b
            if k in v:quad+=2*a*b*(270*g.dot(i,j)+618)**2
    cube=sum(a*b for i,a in c.items()for j,b in v.items()if add(i,j)in v)
    return [g.bias**2,g.lin**2*F(sum(v.values()),g.L),
            F(quad,1500**2*g.L**2),F(cube,6*g.L**3)]

def bounded(v):
    return [g.end(x,True,30)for x in v]

def propagate(receipt,field,pieces):
    v=defaultdict(F)
    left=0
    per={}
    for group,row in receipt['groups'].items():
        errors=[up(F(x,1<<receipt['squared_bits']))for x in row[field]]
        left+=up(F(sum(row[field]),1<<receipt['squared_bits']))
        assert not errors[0]
        part=defaultdict(F)
        for n in range(1,8):
            if errors[n]:
                assert n+len(group)<=8
                part[n-1]+=errors[n]*up(F(n*g.q[-1],500))
        for k in enc(group):
            after=defaultdict(F)
            q=g.q[g.K[k]]
            for r,w in part.items():
                after[r+1]+=w*up(F(500*(r+1),q))
                if r:after[r-1]+=w*up(F(500*r,q))
            part=after
        for m,w in part.items():v[m]+=w
        per[group]=bounded(errors)
    v=[v[j]for j in range(8)]
    result=[F(0)]*11
    for m,w in enumerate(v):
        for j,c in enumerate(pieces):
            for l in range(min(m,j)+1):
                k=m+j-2*l
                size=comb(m,l)*comb(j,l)*fac(l)
                result[k]+=w*size*up(c*F(fac(k),fac(m)*fac(j)))
    return dict(pre_by_group=per,pre_sum=bounded([left])[0],
                vector_by_degree=bounded(v),scalar_by_degree=bounded(result),
                centered_scalar=bounded([up(sum(x*x for x in result[1:]))])[0],
                vector=bounded([up(sum(x*x for x in v))])[0],
                scalar=bounded([up(sum(x*x for x in result))])[0])

if __name__=='__main__':
    raw=json.loads((here/'checked.json').read_bytes())
    s=force()
    result=dict(force_squared=list(map(str,s)),
                center=propagate(raw,'squared_radius',s),
                old=propagate(raw,'squared_vs_old',s))
    for k in ('center','old'):
        print(k,*(result[k][v]for v in ('pre_sum','vector','scalar')))
    dest=here/'transfer.json'
    if '--write'in sys.argv:
        with dest.open('x',encoding='ascii')as f:
            json.dump(result,f,indent=1);f.write('\n')
    elif dest.exists():assert result==json.loads(dest.read_bytes())
