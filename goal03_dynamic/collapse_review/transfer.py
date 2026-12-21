"""Audit collapse/transport.py and moments.py using a monomial lift and a Gaussian MGF."""
import json,sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb,factorial as fac,lcm
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'collapse'))
import transport as tr
import moments as mm
assert __debug__
def load(k):return json.loads((root/'collapse'/(k+'.json')).read_bytes())
D=250000
M,N=8,18
h=F(1,250)
Q={'a':47974+2*20974,'d':11974+47974+20974}

def monomial(j,n):
    return {j+i:comb(n,j)*comb(n-j,i)*(-1)**i for i in range(n-j+1)}

def basis(i,j,a,b,N):
    # coefficient of B^N_{ij} for s^a r^b, times N!
    if i<a or j<b:return 0
    return comb(i,a)*fac(a)*comb(j,b)*fac(b)*fac(N-a-b)

@cache
def lift(key,hx):
    # h exp(c y /D) removed. Expand lambda and rho in ordinary powers first.
    n=N-M
    weight=fac(n)*D**n
    result={}
    for t in range(M+1):
        p=Counter()
        for m,d in monomial(t,M).items():
            for z in range(n+1):
                a=m if hx else z
                for j in range(a+1):
                    p[m+z-j,j]+=d*comb(a,j)*Q[key]**z*(weight//(fac(z)*D**z))
        for i in range(N+1):
            for j in range(N+1-i):
                u=sum(w*basis(i,j,a,b,N) for (a,b),w in p.items())
                result[i,j,t]=F(u,weight*fac(N))
    return result

def lift_test():
    count=0
    for i,row in enumerate(tr.elev()):
        for j,v in enumerate(row):
            raw=sum(basis(i,0,a,0,20)*u for a,u in monomial(j,M).items())
            assert F(raw,fac(20))==v
    for key in ('a','d'):
        for y,hx in [(0,True),(0,False),(1,True),(1,False),(2,True)]:
            mat,err=tr.matrix(key,y,hx)
            c=Q[key]
            xt=F(c*y,D)
            approx=sum(xt**i/fac(i) for i in range(61))
            assert 0<=xt<1
            # Upper bound covers constant error plus the matrix floor.
            for (i,j,t),v in lift(key,hx).items():
                assert abs(mat[i,j][t]-v*h*approx)<F(2,10**33)
                count+=1
            assert 2*(M+1)*F(1,10**33)+h*(
                6*F(c,D)**11/fac(11)+6/fac(61))<=err
    return count

def moments():
    calls=set()
    saved=mm.even
    def seen(k,a,b):
        calls.add((k,a,b))
        return saved(k,a,b)
    mm.even=seen
    try:checked=mm.run()
    finally:mm.even=saved
    assert {str(k):row for k,row in checked.items()}==load('moments')
    # MGF for each independent circular pair at precision (K+2.974).
    slots=Counter(9*sum(x*x for x in v) for v in product(range(-3,4),repeat=3)
                  if 0<sum(x*x for x in v)<=9)
    assert sum(slots.values())==122 and all(n%2==0 for n in slots.values())
    scale=lcm(*(2974+1000*k for k in slots))
    def extend(p,k):
        c=2000*(scale//(2974+1000*k))
        v=p.copy()
        for j in range(1,len(v)):v[j]+=c*v[j-1]
        return v
    n=max(a for k,a,b in calls)
    p=[1]+[0]*n
    for k,f in slots.items():
        for _ in range(f//2):p=extend(p,k)
    @cache
    def extra(k,b):
        return extend(extra(k,b-1),k) if b else p
    for k,a,b in calls:
        exact=F(extra(k,b)[a]*fac(a)*fac(b),scale**a)*F(1000,2974+1000*k)**b
        assert exact<=saved(k,a,b)<exact*(1+F('1e-15'))
    # Reconstruct the marked slot combinatorics without c.tables().
    for slot,dim in enumerate((6,12,24)):
        data=Counter()
        legs=[0,1,1,2]
        legs.remove(slot)
        def vec(bits):
            return tuple(sum(t for k,t in zip(legs,bits) if k==j) for j in range(3))
        def tag(v):return ''.join(str(n+int(i==slot)) for i,n in enumerate(v))
        for use in product((0,1),repeat=6):
            r,s=vec(use[:3]),vec(use[3:])
            lab=tuple(x+y for x,y in zip(r,s))
            data[lab,tag(r),tag(s)]+=dim
        assert data==Counter({(k[1:],r,s):f for k,rows in mm.tables[slot].items() for r,s,f in rows})
    return dict(moment_entries=sum(len(r) for row in checked.values() for r in row.values()),
                distinct_even=len(calls),max_power_V2=n,marked_masks=3*64)

def run():
    m=moments()
    count=lift_test()
    assert tr.run()==load('transport')
    p=load('params')
    assert set(p)=={a+str(i) for a in Q for i in range(3)}
    info=load('two')['rows']
    for a in Q:
        roots=list('acdd')
        roots.remove(a)
        for i in range(3):
            for b in set(roots):
                rows=[t for t in info if t['pair']==a+b and t['x']==i and all(r==-1 for _,r in t['rem'])]
                assert len(rows)==2*i+1
                assert sum(roots.count(b) for t in rows)==(2*i+1)*(2 if b=='d' and a!='d' else 1)
    return dict(**m,triangle_matrix_entries=count,endpoint_matrix_entries=21*9,
                reassigned_rows=sum(len(g) for g in tr.batches().values()),
                reproduced=['moments.json','transport.json'])
if __name__=='__main__':print(json.dumps(run(),indent=2))
