"""Pure stdlib. Exact rational dominance certificate conditional on archived floats."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod
from statistics import stdev
from hashlib import sha256
src=Path(__file__).with_name('frozen64.csv').read_bytes()
assert sha256(src).hexdigest()=='2bd6b34a2e5e8e941f5dbf1f10b5cf053f8196d69201dfedb2901e470cfdc213'
rows=[[F(float(a)) for a in l.split(',')] for l in src.decode().splitlines()[1:]]
assert len(rows)==64 and all(len(r)==10 for r in rows)
def replay(a):
    ans=[]
    for row in rows:
        s=sum(row[1:5])/4
        x,y=row[5],row[6:]
        z=sum(y)/4
        u=sum(i*j for i,j in combinations(y,2))/6
        lo=10**6*(2*(a*a*x*x+2*a*(1-a)*x*z+(1-a)**2*u)+F(2,3)*prod(y))
        # Upper on the nonnegative order-six envelope by G_3(s,z).
        assert abs(s)<1
        hi=lo+10**6*F(2,5)*z**6/(1-s*s)
        ans.append((lo,hi))
    l,h=zip(*ans)
    print('weight',a,'mean interval (display only)',float(sum(l)/64),float(sum(h)/64),
          'nominal SE without sixth+ term',stdev(l)/8)
    return sorted(l,reverse=True)
def witness(y,caps,levels,permille):
    assert len(caps)+1==len(levels)==len(permille) and sum(permille)==1000
    assert all(y[i-1]>=v for i,v in zip([*caps,64],levels) if i)
    assert all(a>b for a,b in zip(levels,levels[1:]))
    # Exact probability cumulative counts at most caps.
    d={0:1}
    for k,p in zip([*caps,64],permille):
        d={j:sum(w*comb(64-i,j-i)*p**(j-i) for i,w in d.items() if i<=j)
           for j in range(k+1)}
    prob=F(d[64],1000**64)
    mu=sum(v*p for v,p in zip(levels,permille))/F(1000)
    assert prob>F(1,20) and mu>F('32.59986951')
    print('mean floor',mu,float(mu),'P',float(prob))
witness(replay(F(0)),[1,3,7,9,14],[393,222,135,89,20,F('-2.2')],[55,32,63,32,48,770])
witness(replay(F(1,2)),[0,1,6,8,11],[480,228,135,100,53,F('-.59')],[35,8,73,34,41,809])
from decimal import Decimal as D
for name,A,B in [('continuous',('0.00315181353580','44.500503107'),('54.10642743','140.322283053')),
                 ('startup',('0.02098858','1743.115765'),('32.59986951','4751.308779'))]:
    print(name, 'B_lower-A_upper',D(B[0])-D(A[1]),'D width',(D(A[1])/D(A[0])).ln()+2*(D(B[1])/D(B[0])).ln())
