"""Independent signed replay by integrating over ordered fractional parts.
Reads only the earlier six_review cut table and the two published receipts.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import factorial as fac, ceil
from pathlib import Path
import json

assert __debug__
root=Path(__file__).resolve().parents[1]
def load(s):return json.loads((root/(s+'.json')).read_bytes())
cut=load('six_review/cuts')
D=250000
h=F(1,250)
q=(11974,47974,20974,20974)
labels='acdd'
N=52
assert cut['h']==str(h)
assert cut['m_milli']==2974

@cache
def simplex(vertices):
    # Integral of degree-N Taylor polynomial of exp(linear form/D).
    # Complete homogeneous polynomials in *integer* vertex values.
    d=len(vertices)-1
    assert 1<=d<=3 and -3*D<=min(vertices)<=max(vertices)<=0
    c=[1]+[0]*N
    for v in vertices:
        for i in range(1,N+1):c[i]+=v*c[i-1]
    m=1
    z=c[-1]
    for i in range(N-1,-1,-1):
        m*=D*(i+d+1)
        z+=m*c[i]
    return z

@cache
def domains(cells):
    # Ordered physical times, largest first. Fractions have arbitrary rank
    # subject to the order constraint when integer parts coincide.
    d=len(cells)
    out=[]
    for ranks in permutations(range(1,d+1)):
        interior=tuple(c*(d+1)+r for c,r in zip(cells,ranks))
        if interior!=tuple(sorted(interior,reverse=True)):continue
        corners=[tuple(c+(r>i) for c,r in zip(cells,ranks)) for i in range(d+1)]
        out.append((interior,corners))
    return out

def integrate(row,corners,decay):
    j=row['cell']
    d=len(corners)-1
    val=cap=F()
    for a,b,c in row['exponents']:
        v=tuple(sorted(-a-b*(j+1-p[0])-r for p,r in zip(corners,decay)))
        val+=F(c)*simplex(v)
        cap+=abs(F(c))
    return (h**(d-1)*val/(fac(N+d)*D**N),
            h**(d-1)*cap*3**(N+1)/(fac(N+1)*fac(d)))

def compute():
    values,errors=Counter(),Counter()
    def put(key,result):
        x,e=result
        values[key]+=x
        errors[key]+=e
    for row in cut['groups']:
        j=row['cell']
        history=row['history']
        def times(x):return [x if b==-1 else b for b in history]
        def discount(x,t,y,forward=True):
            return sum(b*(max(0,y-v)+int(forward)*max(0,v-t))
                       for b,v in zip(q,times(x)))
        (_,corners),=domains((j,))
        put('direct_initial',integrate(row,corners,
            [sum(b*v for b,v in zip(q,times(x))) for x, in corners]))
        for l in range(j+1):
            for (x,y),corners in domains((j,l)):
                # x,y in integer thirds at the interior point.
                R=[x if b==-1 else 3*b for b in history]
                for key in ('plain','forward'):
                    w=integrate(row,corners,[discount(a,b,b,key=='forward') for a,b in corners])
                    for i in range(4):
                        if R[i]<y:put((key,labels[i],(x-y)//3),w)
            for n in range(l,j+1):
                for (x,t,y),corners in domains((j,n,l)):
                    # x,t,y now in integer fourths. Use physical times and
                    # clip directly, without the forward/reverse cell formulas.
                    R=[x if b==-1 else 4*b for b in history]
                    w=integrate(row,corners,[discount(*p) for p in corners])
                    for i,a in enumerate(R):
                        if a>=y:continue
                        for m,b in enumerate(R):
                            if b<=t:continue
                            def stamp(v):
                                s=min(t,max(y,v))
                                return 0 if s==y else -1 if s==t else s//4-l
                            rem=tuple(sorted((min(u,2),stamp(r)) for u,r in enumerate(R) if u not in (i,m)))
                            pair=labels[i]+labels[m]
                            if any(r>0 for u,r in rem):tag=(j-l,n-l,'middle')
                            else:
                                kind='x_high' if (x-y)%4>(t-y)%4 else 't_high'
                                tag=((x-y)//4,(t-y)//4,kind)
                            put((pair,rem,*tag),w)
    return values,errors

def fmt(v):
    n=10**30
    a=v*n//1
    return ('-' if a<0 else '')+str(abs(a)//n)+'.'+str(abs(a)%n).zfill(30)

def run():
    v,e=compute()
    ref=load('collapse/kernels')
    two=load('collapse/two')
    checks=0
    def verify(row,items):
        nonlocal checks
        z=sum(v[k]*w for k,w in items)
        r=sum(e[k]*abs(w) for k,w in items)
        l,u=map(F,row['signed'])
        assert l<=z-r and z+r<=u,(float(l),float(u),float(z),float(r))
        checks+=1
        return fmt(z)
    out={'direct_initial':verify(ref['direct_initial'],[('direct_initial',1)])}
    for key in ('plain','forward'):
        out[key]={}
        for tag,row in ref[key].items():
            prev=[]
            for i,part in enumerate(row['rows']):
                items=[((key,a,i),F(b,1000) if tag=='qsum' else 1)
                       for a,b in zip('acd',q) if tag in (a,'sum','qsum')]
                verify(part,items)
                prev.extend(items)
            out[key][tag]=verify(row,prev)
    tags=set()
    for row in two['rows']:
        key=row['pair'],tuple(map(tuple,row['rem'])),row['x'],row['t'],row['kind']
        assert key not in tags
        verify(row,[(key,1)])
        tags.add(key)
    assert tags=={k for k in v if len(k)==5}
    out['pairs']={tag:verify(row,[(k,1) for k in tags if k[0]==tag])
                  for tag,row in two['by_pair'].items()}
    assert sum(e.values())<F('1e-35')
    return dict(order=N,checks=checks,simplices=simplex.cache_info().currsize,
                classes=dict(Counter(k[-1] for k in sorted(tags))),
                rounded_down_30=out,combined_error_upper='1e-35')

if __name__=='__main__':print(json.dumps(run(),indent=2))
