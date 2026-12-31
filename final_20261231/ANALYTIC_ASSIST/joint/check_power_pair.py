"""Exact finite-window and static sign conventions for POWER_PAIR_ZH."""
from fractions import Fraction as F

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def main():
    for i in range(-17,18):
        x=[F(i,7),F(3-i,5)]
        y=[F(i-2,3),F(i+1,11)]
        for l in (F(2),F(1,3),F(15,7)):
            pm=[a+l*b for a,b in zip(x,y)]
            pp=[a-l*b for a,b in zip(x,y)]
            assert dot(pm,pm)-dot(pp,pp)==4*l*dot(x,y)
            I,J,B=x[0],y[1],x[1]
            assert ((I-l*J)**2-(I+l*J)**2)/(4*l)+I*B==I*(B-J)
    for T in (F(1,5),F(2),F(7,19)):
        for n in range(1,14):
            # d_U(t)=t^n. d_U(0)=0, triangular integral of d'_U.
            assert n*(T**n/n-T**n/(n+1))==T**n/(n+1)
            # d_W(t)=t^n. Time integration of a running primitive.
            assert T**(n+1)/(n+1)-T**(n+1)/(n+2)==T**(n+1)/((n+1)*(n+2))
    print("PASS: 105 power polarizations and 39 triangular derivative identities")
if __name__=='__main__':
    main()
