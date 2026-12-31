"""Verify BACKWARD_ZH on a rational directed ring with nonuniform stationary weights."""
from fractions import Fraction as F
from itertools import product

rates=(1,2,4)
p=(F(4,7),F(2,7),F(1,7))
def mean(a):
    return sum(x*y for x,y in zip(a,p))
def inner(a,b):
    return mean([x*y for x,y in zip(a,b)])
def resolvent(d,x,back=False):
    # Continuous-time directed cycle with holding times Exp(rates[i]).
    step=-1 if back else 1
    result=[]
    for i in range(3):
        y=F(0)
        b=F(1)
        for _ in range(3):
            k=d/(d+rates[i])
            y+=b*k*x[i]
            b*=1-k
            i=(i+step)%3
        result.append(y/(1-b))
    return result

def main():
    inv=lambda a:[1/x for x in a]
    n=0
    for d in map(F,['.125','.5','1','7']):
        for g in product([F(0),F(1),F(16)],repeat=3):
            z=resolvent(d,g,True)
            assert mean(z)==mean(g)
            for w in ([F(3),F(1),F(9)],[F(7),F(4),F(1)]):
                rho=resolvent(d,w)
                assert inner(rho,g)==inner(w,z)
                assert inner(g,inv(rho))<=inner(z,inv(w))
                assert inner(z,inv(w))==inner(g,resolvent(d,inv(w)))
            u=resolvent(d/3,z,True)
            assert resolvent(d/3,g,True)==[(a+2*b)/3 for a,b in zip(z,u)]
            n+=1
    print("PASS:",n,"backward resolvent, terminal coarse bound and Jensen checks")
if __name__=='__main__':
    main()
