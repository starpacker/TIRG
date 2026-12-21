"""Rational checks for the stationary five-frame KL / affinity comparison."""
from fractions import Fraction as F
from functools import cache
from math import ceil, factorial, isqrt
from pathlib import Path
import json

assert __debug__
here = Path(__file__).resolve().parent
read = lambda file: json.loads(file.read_bytes(), parse_float=F)
tab = read(here.parent / 'joint/table.json')
noise = read(here.parents[1] / 'goal03r4_next/baseline.json')['development']['camera_noise']
assert len(noise) == 3 and min(noise) > F('.00022365')
Lambda = 22360
assert 1 + 5/F('.00022365') < Lambda
I = F('.0069')
for key in 'AB':
    assert F(tab['camera_KL_nats'][key]['I_0_ss'][1]) <= I

unit = 10**28
def down(x): return F(x*unit//1,unit)
def up(x): return -down(-x)
def sqrt(x): return F(isqrt(x*unit**2//1)+1,unit)
def dec(x):
    i = ceil(x*10**9)
    return f'{i//10**9}.{i%10**9:09}'

@cache
def negsmall(x):
    assert F(1,2) <= x <= 1
    t = 1-x
    n = 100
    y = sum(t**j/j for j in range(1,n+1))
    return down(y),up(y+t**(n+1)/((n+1)*x))
@cache
def log(x):
    x = F(x)
    assert x>0
    if x>1:
        lo,hi = log(1/x)
        return -hi,-lo
    k = 0
    while x<F(1,2):
        x *= 2
        k += 1
    lo,hi = [a+k*b for a,b in zip(negsmall(x),negsmall(F(1,2)))]
    return -hi,-lo
def lu(x): return log(x)[1]
def mills(a,n):
    # Endpoint for a positive continued fraction. Odd n below, even n above.
    x = F(0)
    for i in range(n,0,-1):
        x = i/(a+x)
    return 1/(a+x)

r,t,eps,delta = F(12),F('.38'),F('.006'),F('.001')
C = 1550
B = 15*lu(1/(1-2*t))
G = (1-1/sum((r/2)**k/factorial(k) for k in range(51)))**2
h0 = F('12.31')
assert log(C*G/I)[0] > h0
def T(h): return sqrt((h+r+B+lu(1/eps))/t)
def lsi(h):
    m = 2*Lambda*(1+eps)/(h-lu(1+eps))
    assert m>0
    return (r+m+sqrt(m)*(sqrt((h+B)/t)+T(h)))/G
assert lsi(h0)<5000 and lsi(96)<C
def band(lo,hi,a):
    fac = 1+eps+delta
    # pi < 22/7. Verify barPhi(a) >= fac * exp(-lo).
    lower, upper = down(mills(a,31)),up(mills(a,32))
    assert lower>0 and upper>lower
    check = a*a/2+lu(F(44,7))/2+lu(fac/lower)
    assert check <= lo
    m1 = fac*sqrt(F(Lambda))*(1/lower-a)
    m2 = fac*Lambda*(1+a*a-a/upper)
    assert m1>0 and m2>0
    half_R2 = 2*Lambda*(hi+lu(2/delta)+15*lu(2))
    K = hi+lu(2/delta)+15*lu(half_R2)+lu(F(1,factorial(15)))
    x = (r+K+T(hi)*m1+m2/2)/G
    assert x < C
    return dict(h_lo=dec(lo),h_hi=hi,a=dec(a),h_test_ub=dec(check),
                K=dec(K),T=dec(T(hi)),d1=dec(m1),d2=dec(m2),ratio_ub=dec(x))
edges = [h0,13,15,20,30,45,70,96]
cuts = [4437,4583,4985,5877,7355,9147,11542]
assert len(cuts)+1==len(edges)
result = dict(scope='continuous stationary A/B, five frames each, I <= .0069',
              whitened_real_dimension=30,Lambda=Lambda,ratio_lower=4,ratio_upper=C,
              LSI_only_ub=dec(lsi(h0)),tail_96_ub=dec(lsi(96)),
              bands=[band(lo,hi,F(a,1000)) for lo,hi,a in zip(edges,edges[1:],cuts)])
if __name__=='__main__':
    output = json.dumps(result,indent=2)+'\n'
    print(output,end='')
