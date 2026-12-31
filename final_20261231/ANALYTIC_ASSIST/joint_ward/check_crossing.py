"""Algebraic check of oriented crossing and the triangular occupation identity."""
from fractions import Fraction as F

def check(ok):
    if not ok:
        raise ArithmeticError("crossing identity")

def main():
    # A nonsymmetric equal-marginal joint mass. No simulated dynamics.
    x=[-4,-1,1,2,8]
    edge=[(x[i],x[(i+j)%5],F(w,60))
          for i in range(5) for j,w in [(0,2),(1,6),(2,3),(-1,1)]]
    check(sum(w for _,_,w in edge)==1)
    m=sum(a*w for a,b,w in edge)
    bmean=sum(b*w for a,b,w in edge)
    check(m==bmean)
    def flux(q):
        l=sum((b-a)*w for a,b,w in edge if a<=q)
        r=sum((b-q)*((a<=q)-(b<=q))*w for a,b,w in edge)
        check(l==r and r>=0)
        return r
    integral=F()
    for lo,hi in zip(x,x[1:]):
        f=flux(lo)
        check(f==flux(F(lo+hi,2)) and f==flux(F(2*lo+hi,3)))
        integral+=(hi-lo)*f
    check(integral==sum((b-a)**2*w/2 for a,b,w in edge))
    check(integral==sum((a-m)*(a-b)*w for a,b,w in edge))
    # Orthogonal projection of a time integral onto the initial value.
    for a,b in [(F(1,7),F(1,23)),(F(1,2),F(1,5)),(F(0),F(0))]:
        check(F(1,2)-a+b-(1-a)**2/2==b-a*a/2)
    for barrier in [F(2),F('3.25')]:
        # Mean clock load 1/4, first passage through 1/2.
        check((barrier+F(1,170))*F(1,16)/(F(1,4)-F(3,2)*F(1,16))>
              (F('.802') if barrier==2 else F('1.302')))
        b=barrier+F(1,170)
        check(2*b/3>(F('1.337') if barrier==2 else F('2.170')))
        j=F('.067') if barrier==2 else F('.160')
        check(F(3,8)/b<(F(1,2)-j)**2)
    print("PASS: oriented flux, variance subtraction and first-passage factors")

if __name__=='__main__':
    main()
