"""Short-edge norm, shell weights and exponents of LOW_HIGH_ZH."""
from fractions import Fraction as F
from itertools import product

def main():
    assert -F(1,2)+F(13,12)/3==-F(5,36)
    assert 32*F(5,36)>4
    assert 4*F(3,5)/3==F(4,5)
    for R in [3,4,5,6,7,8,16,32]:
        H={(x,y,z) for x,y,z in product(range(-R,R+1),repeat=3)
           if 2<=x*x+y*y+z*z<=R*R}
        edges=[2*x-1 for x,y,z in H if (x-1,y,z) in H]
        assert max(map(abs,edges))<=2*R
        value=F(sum(i*i for i in edges),len(H)*R*R)
        assert 0<value<=4
        print("R",R,"N_H",len(H),"R^2 w_R",value)
    print("PASS: short Fourier edge and weighted score powers")

if __name__=='__main__':
    main()
