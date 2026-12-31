"""Exact constants and partition identities in LEVELS_ZH."""
from fractions import Fraction as F
from math import factorial

def main():
    t=F('1.59')
    lower=sum(t**j/factorial(j) for j in range(10))
    assert lower*(2-t)>2 and t*(2-t)<F('.81')**2
    for b,th in [('4.16','2.56'),('8.36','5.16')]:
        assert F(b)>F('1.62')*F(th)
    # Energy densities n_i and layer probabilities p_i. Exact optimal mixture.
    p=[F(1,9),F(1,3),F(5,9)]
    nroot=[F(6),F(1),F(1,10)]
    f=[F(2),F(-1,3),F(1,11)]
    integral=sum(x*y for x,y in zip(p,nroot))
    w=[x*y/integral for x,y in zip(p,nroot)]
    assert sum(w)==1
    assert sum(x*x*z*z/y for x,z,y in zip(p,nroot,w))==integral**2
    assert sum(x*z*z for x,z in zip(p,nroot))>integral**2
    assert sum(x*z for x,z in zip(p,f))==sum(y*(x/y)*z for x,y,z in zip(p,w,f))
    # Holder range and exact exponent identity for gamma=2/3, alpha=3/4.
    alpha,gamma=F(3,4),F(2,3)
    p0=F(21,20)
    assert 2*(1-gamma)<alpha and gamma*p0/(2-p0)<alpha
    print("PASS: tail exponents, optimal reweighting, mixed signs and log bound")
if __name__ == '__main__':
    main()
