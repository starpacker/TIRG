"""Real trigonometric audit, independent of the Fourier count and integration by parts."""
from itertools import product
from fractions import Fraction as F
from math import comb
def cosine(n):
    return F() if n%2 else F(comb(n,n//2),2**n)
def moment(degree,gradient=False):
    # phi=4*(c1*c2+c2*c3+c3*c1), c_j=cos(2 theta_j).
    # Gradient squared on first axis: 576*(1-c1^2)*(c2+c3)^2.
    val=F()
    for missing in product(range(3),repeat=degree):
        i,j,k=[degree-missing.count(x)for x in range(3)]
        if gradient:
            val+=3*576*(cosine(i)-cosine(i+2))*sum(comb(2,l)*cosine(j+l)*cosine(k+2-l)for l in range(3))
        else:val+=cosine(i)*cosine(j)*cosine(k)
    return val*4**degree
def audit():
    assert [moment(i) for i in range(5)]==[1,0,12,48,540]
    a,b,c=[moment(i,True) for i in range(3)]
    assert (a,b,c)==(864,1728,12960)
    assert b==2*a
    assert c-4*b+4*a==132*72
    assert b*b/(moment(2)*(c-4*b+4*a))==F(288,11)
    print("Real-coordinate verification passed.")
if __name__=='__main__':audit()
