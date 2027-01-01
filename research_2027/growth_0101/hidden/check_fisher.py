"""Exact algebra checks for FISHER_ZH.md. No SDE run or empirical input."""
from fractions import Fraction as F
from itertools import product

R = 2
B = {(0, 0, 0), (1, 0, 0), (-1, 0, 0)}
P = {k for k in product(range(-R,R+1), repeat=3) if sum(v*v for v in k) <= R*R}
H = P - B
assert all(tuple(-v for v in k) in B for k in B)

def field(seed, mask=P):
    # Hermitian integer Fourier coefficients stored as exact small complex integers.
    return {k: complex((seed + sum(v*v for v in k)) % 5 - 2,
                       sum((seed+i)*v for i,v in enumerate(k)))
            for k in sorted(mask)}

def add(*terms):
    out = {}
    for factor, values in terms:
        for k, value in values.items():
            out[k] = out.get(k,0) + factor*value
    return {k:v for k,v in out.items() if v != 0}

def multiply(f,g,gradient=False):
    out = {}
    for k,c in f.items():
        for l,d in g.items():
            n = tuple(x+y for x,y in zip(k,l))
            factor = -sum(x*y for x,y in zip(k,l)) if gradient else 1
            out[n] = out.get(n,0) + factor*c*d
    return out

def cube(x):
    return multiply(multiply(x,x),x)

def project_high(x):
    return {k:v for k,v in x.items() if k in H and v != 0}

def active(x):
    # Here the common factor R**(-2) is suppressed on both sides.
    return multiply(x,x,gradient=True)

for s in range(1,5):
    x,y = field(s,B),field(s+3,H)
    X = add((1,x),(1,y))
    assert project_high(add((1,cube(X)),(-1,cube(y)))) == project_high(add(
        (3,multiply(multiply(y,y),x)), (3,multiply(y,multiply(x,x))), (1,cube(x))))
    assert project_high(add((1,active(X)),(-1,active(y)))) == project_high(add(
        (2,multiply(x,y,gradient=True)), (1,active(x))))
    # Mixed second derivative, centered difference is exact for a cubic.
    z,e = field(s+1),field(s+4,H)
    for fun,mixed in [(cube,multiply(multiply(X,z),e)), (active,multiply(z,e,gradient=True))]:
        diff = add(*[(p*q,fun(add((1,X),(p,z),(q,e))))
                     for p,q in product([-1,1],repeat=2)])
        assert project_high(diff) == project_high(add((24 if fun == cube else 8,mixed)))
    assert max(abs(v) for v in diff.values()) < 2**50

# Volume powers for tau=V^{-alpha}, the Ito/Malliavin norms and Girsanov cutoff.
alpha = F(1,2)
div_second_moment = max(1+alpha,2-alpha,F(3,2)-alpha)
assert div_second_moment == F(3,2)
fisher_scaled = div_second_moment/2 - 1
assert fisher_scaled == -F(1,4)
assert fisher_scaled/2 + F(1,16) == -F(1,16)
assert div_second_moment/2 - F(1,2) == F(1,4)
print("OK: H-projected cubic and active expansions, two mixed derivatives,")
print("    divergence exponent 3/2, scaled Fisher -1/4, stopped error -1/16.")
