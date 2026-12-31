"""Exact arithmetic for ANGLE_CLOCK_ZH."""
from fractions import Fraction as F

def main():
    S=list(map(F,["1","1.1","1.25","1.5","2","3","4"]))
    for B,row in [(F("4.16"),[7596,4667,3139,1836,726,105,1]),
                  (F("8.36"),[8803,6246,4686,3208,1754,672,287])]:
        for s,lower in zip(S,row):
            x=B+s-2-s*B*F(lower,10000)
            assert x>0 and x*x>4*(s-1)*(B-1)
    n=0
    for i in range(20):
        for j in range(20):
            k=F(i,10)
            m=F(j,10)
            if k*m>=1:
                continue
            J=k*k/(1+k*k)
            s=1+m*m
            # x=(I-k R_{pi/2})^-1 (1,m)
            r=(1-k*m)/(1+k*k)
            y=(m+k)/(1+k*k)
            assert J*s<1 and r>0
            assert (r-1+J)**2==J*(1-J)*(s-1)
            assert r*r/(r*r+y*y)==(1-k*m)**2/((1+k*k)*s)
            n+=1
    print("PASS: 14 angle thresholds and",n,"simultaneous planar equalities")
if __name__=='__main__':
    main()
