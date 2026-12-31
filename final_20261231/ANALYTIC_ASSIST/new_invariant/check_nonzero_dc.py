"""Verify observed linear/quadratic matching and integrating-factor signs."""
from sympy import symbols, expand
q, p, d, k, a, D, J, b_w, m, r, s = symbols("q p d k a D J b_w m r s")
def observed(r, s):
    psi_sq = -6*r + 12*p*s
    psi = -6*s
    return -psi_sq*d/6 - psi*(2*p*d+d**2)/6

assert expand(observed(r, s)-r*d-s*d**2) == 0
w = observed(0, 1)
u = observed(a*k+k*(J+m)-1, k*p/6)
delta_drift = -(J+m)*d-p*d**2/6-d**3/18
k_drift = 1-a*k+k*w/18
joint_drift = k*delta_drift + d*k_drift - 2*D*k*b_w/18
assert expand(joint_drift+u+2*D*k*b_w/18) == 0
print("PASS: exact observed drift, shared-noise correction and cubic cancellation")
