"""Exact signs in the two observed feedback channels; no physical data."""
from sympy import expand, symbols
p, d, beta, A, F = symbols("p d beta A F")
q = p + d
def scalar(v):
    return F + (beta - A/6)*v - v**3/18

def channel(x, y):
    # x = inner product with H psi^2, y = inner product with psi
    return -x*(q-p)/6-y*(q**2-p**2)/6

first = channel(-6, 0)
second = channel(6*beta-A+p**2, -p)
assert expand(first - d) == 0
assert expand(second - ((A/6+p**2/6-beta)*d+p*d**2/6)) == 0
assert expand(scalar(q)-scalar(p)+second+d**3/18) == 0
assert expand((q**2+q*p+p**2)/18-d**2/72-(q+p)**2/24) == 0
print("PASS: linear observer gain, linear and quadratic matching, cubic remainder")
