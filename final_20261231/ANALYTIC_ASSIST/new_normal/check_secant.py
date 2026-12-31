"""Directed integer verification for the true zero-mode secant certificate.
The sums bound a deterministic continuum Fisher inequality. No physical data.
"""
from fractions import Fraction
from math import isqrt

N = 8192
Q = 10**12
pi4over3_lower = Fraction(418878,100000)
def up(p,q):
    return (p+q-1)//q

def lower_A(h):
    # r <= h/1000. Radius u lies in [(i-1)/N, i/N].
    total=0
    for i in range(1,N+1):
        x = up(9*i*i*Q,N*N) + up(h*Q,6000)
        d36 = up((25000+7*(h-1040))*Q,72000)
        c = d36 + up(1296*i*i*(h+1404)*Q,10**7*N*N)
        radical = isqrt(x*x+c*Q)+1
        reciprocal = 2*Q*Q//(x+radical)
        total += (3*i*i-3*i+1)*reciprocal
    return pi4over3_lower*Fraction(total,Q*N**3)

nodes = list(range(1040,1100,5))+list(range(1100,1400,20))+list(range(1400,4400,100))
assert nodes[0]==1040 and nodes[-1]>=4216 and all(l<h for l,h in zip(nodes,nodes[1:]))
bounds=[]
for l,h in zip(nodes,nodes[1:]):
    lower = Fraction(l,1000)+3*lower_A(h)
    assert lower>Fraction(4216,1000), (l,h,lower)
    bounds.append(lower)
print("PASS: r + 3 A > 4.216 on",len(bounds),"intervals")
print("minimum certified lower bound rounded down in millionths:",min(bounds)*10**6//1)

