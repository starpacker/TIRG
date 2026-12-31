"""Exact radial loss, cutoff and limiting constants in TRUNCATED_ZH."""
from fractions import Fraction as F

def main():
    # x=S/(H^2+S), g^2=1-x. Radial derivative / g^(3/2) = 1-3x/2.
    # Its squared deficit is x(3-9x/4); verify both endpoints of the affine term.
    for x in (F(0),F(1)):
        assert 3-9*x/4 > 0
        assert 1-(1-3*x/2)**2 == x*(3-9*x/4)
    for S in (0,1,7,10**12):
        for H in (1,2,8,10**3):
            g2=F(H**2,H**2+S)
            assert 1-F(S,H**2+S) == g2
            assert g2*S**2<=H**2*S
    for cap,w,l in [(4,'.062319','4.16'),(8,'.029030','8.36')]:
        assert cap+F('.0105')/F(w)>F(l)
    # v=1 except for a spike R^2 with probability R^-3:
    # order 5/4 stays bounded but raw second moments diverge.
    for j in (2,4,8,16):
        R=j**2
        assert F(j**5,R**3)==F(1,j)
        assert F(R**4,R**3)==R
        assert F(R**2,R**3)==F(1,R)
        assert F(R**2,R**3)*j**2==1
    print("PASS: radial energy, rational thresholds and escaping second-moment example")

if __name__ == '__main__':
    main()
