"""Small exact bound using original certified residual norms, no source replay or trajectories."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json, hashlib
ROOT=Path(__file__).resolve().parents[1]
M=ROOT/'tirg_original_ca938c0/goal03_dynamic/density_history_filter/moments.json'
S=ROOT/'tirg_original_ca938c0/goal03_dynamic/density_history_filter/moments.py'
H=ROOT/'tirg_original_ca938c0/goal03_dynamic/hodge_force/check.py'
D=json.loads(M.read_text())['1']
N=10**15
def sqrt_lo(x):
    assert x>=0
    return F(isqrt((x*N*N).numerator//(x*N*N).denominator),N)
def sqrt_hi(x):
    a=sqrt_lo(x);return a if a*a==x else a+F(1,N)
def decimal_upper(x,k=12):
    n=10**k; a=-((-x.numerator*n)//x.denominator)
    return f'{a//n}.{a%n:0{k}d}'
def decimal_lower(x,k=12):
    n=10**k;a=x.numerator*n//x.denominator
    return f'{a//n}.{a%n:0{k}d}'
P={};d={};q={}
for label,key,K in [('b','d',18),('c','c',45)]:
    q[label]=F(K)+F('2.974')
    d[label]=sqrt_hi(F(D[key]['norm4_squared']))
    disc=d[label]**2+4*q[label]
    yl=(-d[label]+sqrt_lo(disc))/(2*q[label])
    yh=(d[label]+sqrt_hi(disc))/(2*q[label])
    assert 0<=yl<=yh
    P[label]=(yl*yl,yh*yh)
# Poincare true R3 gap r=1, Var |X|² ≤2P.
def upper_A(i,j):
    pi,pj=P[i][1],P[j][1]
    return sqrt_hi(2*pi)*sqrt_hi(sqrt_hi(2*pj+pj*pj))*d[j]
A=upper_A('b','c');B=upper_A('c','b')
Mhi=2*(q['b']*A+q['c']*B)/(q['b']+q['c'])
F1hi=2*Mhi
Jlin=F(1,250)*F1hi
out={
 'scope':'Original actual R3 continuous stationary g=.02,H=0,r=u=1; rigorous coarse absolute signed-source interval via old density prices and actual gap r=1; no source replay or new physical data',
 'original_files_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [M,S,H]},
 'q':{k:str(v) for k,v in q.items()},
 'D4_upper':{k:decimal_upper(v) for k,v in d.items()},
 'P_bounds':{k:[decimal_lower(v[0]),decimal_upper(v[1])] for k,v in P.items()},
 'cross_A_upper':decimal_upper(A),'cross_B_upper':decimal_upper(B),
 'M_bc_abs_upper':decimal_upper(Mhi),'F_prime_abs_upper':decimal_upper(F1hi),
 'h_linear_term_abs_upper':decimal_upper(Jlin),
 'exact_rational':{'A':str(A),'B':str(B),'M_bc_abs':str(Mhi),'F_prime_abs':str(F1hi),'linear_term':str(Jlin)},
 'not_proven':['M_bc sign','finite h nonzero or Jp upper','true correlated source cancellation']
}
(Path(__file__).parent/'M_BC_STATIC_PREFLIGHT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
