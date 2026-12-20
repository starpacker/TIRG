"""Single-box static bound on Re E X_{-b}^2 X_{2b}. Positive rational enclosures."""
from fractions import Fraction as F
from itertools import product
from math import ceil, factorial
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
r = F('2.974')
q, Q = r + 18, r + 72
t = F('.42')
cost_R, cost_N = F('.006391'), F('.012608')
scale = 10**28


def out(x):
    y = ceil(x*10**17)
    return f'{y//10**17}.{y%10**17:017d}'


def root(x, n=2):
    """Round up, not to nearest."""
    assert n >= 1 and x >= 0
    if not x:
        return F()
    k = ceil(x*scale**n)
    a, b = 0, 1 << ((k.bit_length()+n-1)//n)
    while b-a > 1:
        m = (a+b)//2
        if m**n >= k:
            b = m
        else:
            a = m
    assert (b-1)**n < k <= b**n
    return F(b, scale)


def exp_minus(x):
    assert x > 0
    a = y = F(1)
    for j in range(1, 300):
        a *= x/j
        y += a
    return 1/y


def inputs():
    # Reuse proved second moments, no new high-order integration.
    lines = (ROOT/'goal03r16/validation.txt').read_text(encoding='utf-8').splitlines()
    def row(tag):
        s, = (line for line in lines if line.startswith(tag+' ') and ' by pairs ' not in line)
        return list(map(F, s[len(tag):].split()))
    N, R = row('N'),row('R')
    assert len(N)==3 and len(R)==6
    assert sum((u+F('1e-12'))**2 for u in N) < cost_N
    assert sum((u+F('1e-12'))**2 for u in R) < cost_R
    w = json.loads((HERE.parent/'ten/radii.json').read_bytes(),parse_float=F)['W']['6']
    assert w<=F('.4762')
    return w


def lattice():
    K = {i:9*sum(x*x for x in i) for i in product(range(-3,4),repeat=3)
         if 0<sum(x*x for x in i)<=9}
    assert len(K)==122 and sum(k==18 for k in K.values())==sum(k==72 for k in K.values())==12
    peak = F()
    for u,k in K.items():
        price = F()
        for i,s in K.items():
            j = tuple(a-b for a,b in zip(u,i))
            if j not in K:
                continue
            neg = tuple(-x for x in j)
            assert K[neg]==K[j]
            m = tuple(a-b for a,b in zip(i,j))
            price += F(k,(1 if m in K else 2)*s*K[j])
        peak = max(peak,price)
    assert peak<F('1.529')**2
    return sorted(set(K.values())),peak


def gaussian_tail(H,beta):
    v = 81/(81+r)
    u = H*H/(2*v)
    # E[(G-u)_+^2] by shifting the shape-61 density, all coefficients positive.
    positive = sum(u**(60-j)*(j+1)*(j+2)/factorial(60-j) for j in range(61))
    price = 6*F('.18')**2
    assert 80*price==F('15.552')
    return price/beta*(v/H)**2*positive*exp_minus(u)


def displacement(H,beta,d,shells):
    e = gaussian_tail(H,beta)
    h = H/50
    c = 1-F('1.529')*h-6*F('.09')**2/(1-beta)
    m0 = (1-h*d)/r
    mk = {k:(1+k*(c-h/d))/(r+k) for k in shells}
    assert 0<m0<min(mk.values())==mk[9]
    budget = e+cost_N+cost_R/(4*m0)
    S = budget/(mk[9]-m0)
    coeff = {k:(mk[k]-m0)*(r+k) for k in shells}
    return S,coeff,budget,dict(H=str(H),beta=str(beta),d=str(d),e_upper=out(e),
        zero_absorption=str(m0),min_nonzero=str(mk[9]),
        shell_prices={k:str(v) for k,v in coeff.items()},
        joint_budget_upper=out(budget),D_nz_second_upper=out(S))


def triad(a,b,w,s0):
    # sigma_d <= a sqrt(s), sigma_{2b} <= b sqrt(1-s).
    w6 = w*root(F(1,2))*root(F(1,6),6)
    g4,g6,g8 = (root(F(factorial(p//2),q**(p//2)),p) for p in [4,6,8])
    # E|X_d|^4 <= C0+C1*s^1/2+C2*s^5/8
    C0 = g4**4
    C1 = a*(4*g6**3+4*g6*w6**2+w6**3)
    C2 = 6*g8**2*root(a**5*w6**3,4)
    L = root(2*exp_minus(Q*t*t))/Q
    gpair = root(1/(q*Q))
    x = root(C0+C1+C2,4)
    zw = root(t*t*a*a+L*(x+g4)**2)
    cauchy = root(b*b*x**4+a*a*(2*gpair+zw)**2)

    # Affine tangents. All arguments passed to tangent() are nonnegative.
    def tangent(z,u,i,j):
        return root(u**i,j)*((j-i)+i*z/u)/j
    def f(s):
        return C0+C1*tangent(s,s0,1,2)+C2*tangent(s,s0,5,8)
    f0 = f(s0)
    def g(s):
        return t*t*a*a*s+L*(tangent(f(s),f0,1,2)+2*g4*tangent(f(s),f0,1,4)+g4**2)
    alpha = root(f0/(1-s0))
    eta = root(g(s0)/s0)
    def support(s):
        return (b*(alpha*(1-s)+f(s)/alpha)/2
              + 2*a*gpair*tangent(s,s0,1,2)
              + a*(eta*s+g(s)/eta)/2)
    ends = [support(F(i)) for i in range(2)]
    return dict(W_d_L2=out(a), W_2b_L2=out(b), modulus_d_L6_gap=out(w6),
                X_d_L4=out(x), Z_2b_times_W_d_L2=out(zw),
                T228_cauchy_upper=out(cauchy), support_at=str(s0),
                support_endpoints=list(map(out,ends)),T228_abs_upper=out(max(ends)))


def run():
    assert __debug__
    w = inputs()
    shells,peak = lattice()
    S,J,B,base = displacement(F('13.2'),F('.1'),F('2.6'),shells)
    assert F(base['e_upper'])<F('.00521')/80 and S<F('.089937')
    comparison = triad(root(S/(12*q)),root(S/(12*Q)),w,F('.68'))
    assert F(comparison['T228_cauchy_upper'])<F('.00148702')
    S,J,B,sharp = displacement(F('12.64'),F('.149'),F('2.57'),shells)
    assert S<F('.086788')
    result = triad(root(B/(12*J[18])),root(B/(12*J[72])),w,F('.687626'))
    assert F(result['T228_abs_upper'])<F('.00135534')
    return dict(scope='continuous stationary active law, 123 real modes, g=.02',
                target='absolute value of Re E X_(-b)^2 X_(2b), b=(1,1,0)',
                R_dual_second_upper=str(cost_R),N_HS_second_upper=str(cost_N),
                convolution_squared_exact=str(peak),quantile_W6_input=str(w),
                tail_cutoff=str(t),base_displacement=base,base_common_rate=comparison,
                sharp_displacement=sharp,sharp_shell_rates=result,
                T228_abs_upper=result['T228_abs_upper'], sign=None,
                conditional='W6 as in ../ten/PROOF.md. Quadratic displacement alone uses no samples.')


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
