"""Conservative analytic truncation bound, separate from floating-point enclosure.
For max observed camera coefficient <=2, exact rational constants except proven analytic exp bound.
"""
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path
from continuous_cubic_projection import *
# Check exact initial coefficient magnitudes from source rational representations.
mass={1:F(0),3:F(0)}
for W,size in fh.reps():
    n=len(W)
    if n not in (1,3):continue
    k=fh.neg(W[0]);H=W[1:];d=n-1
    src=hd.e0 if d==0 else hd.g(k,*H)
    p=fh.P(k,H)
    coef0=(src+p)/n*fac(n)/multi(W)
    if not coef0:continue
    c=F(str(coef0));mass[n]+=abs(c)*len(fh.images(bytes(fh.index[x]for x in W)))
# raw cubic Wick contraction loses at most 3/q_min <1.5 in l1 linear norm.
raw_mass_bound=mass[1]+F(5,2)*mass[3]
assert raw_mass_bound<2000
# original line kernel <=1.3 per ordered pair, N² bound.
line_bound=F(13,10)*7009+1
assert line_bound<10000
# use separate bounds 10^4 for raw endpoint and raw line polynomial (including sign halves)
# t5 coefficient <= 1.3/12, ordered 5-tuples at most N^4; cubic <= .5*(84+2)*1.3+1/12.
T_bound=F(13,120)*123**4+(F(1,2)*86*F(13,10)+F(1,12))*123**2+1000
assert T_bound<30_000_000
# Conditional camera inverse spectral <=600: stationary OU five-frame covariance
# has min eigen >= tanh(q * .002)/q >= .002 - q²*.002³/3 >1/600. detector noise positive.
assert F(1,500)-F(84**2,3)*F(1,500)**3>F(1,600)
# Mean per-mode coefficient sum with camera amplitude cap 2, q_obs>11.
M_bound=F(5*600*2,11)
C_bound=F(1,11)+F(25*600,11**2)
assert M_bound<600 and C_bound<600
# Gaussian moment expansions up to degree 8: number of singles-and-pairs partitions
tel=[1,1]
for n in range(2,9):tel.append(tel[-1]+(n-1)*tel[-2])
assert tel[-1]==764
# Coefficient sum bound for each local integrand. Derivative of one slot in Stratonovich
# covariance or mean multiplies by at most q_max (for self covariance the half derivative).
B=10_000*30_000_000*84*tel[-1]*600**8
# every exponent rate <=8*84; max split-cell halfwidth .002 => <1.35.
# Triangle mapping t=a+(s-a)u: linear Jacobian, degree 2J-2 Taylor suffices.
# generous global factor 32 bounds endpoints + double domain pieces; omit their small lengths.
out={"scope":"analytic Gauss-Legendre time truncation for continuous polynomial control ONLY; node/weight arithmetic, kernel arithmetic, camera tail and physical likelihood NOT certified","camera_cap":2,"raw_exact_initial_rank1_mass":str(mass[1]),"raw_exact_initial_rank3_mass":str(mass[3]),"raw_initial_L1_bound":str(raw_mass_bound),"dynamic_odd_L1_bound":str(T_bound),"integrand_coefficient_bound":str(B),"q_max_bound":84,"rate_bound":672,"cell_width":.004,"bounds":{}}
for J in (16,20,24,28):
    bd=32*B*4*F(27,20)**(2*J-1)/factorial(2*J-1)
    out["bounds"][str(J)]={"exact":str(bd),"approx":float(bd)}
print(json.dumps(out,indent=2));(here/'continuum_quadrature_bound.json').write_text(json.dumps(out,indent=2)+'\n')
