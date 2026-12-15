"""All numbers used by the acceptance/departure lemma are checked as rationals."""
from fractions import Fraction as Q
from math import isqrt
def hi(y):
    return Q(isqrt(int(y*10**24))+1,10**12)
def far(m,S,d0):
    a=1/m
    L=m*S
    h=Q(1,1000)
    v=h/6-(1+a)/L**2
    assert v>0
    # Use the monotone lower bound dropping H(y), or its combined polynomial.
    # Here 1/24-a sqrt(4hd)/(4h)>0 so combine with the negative cross term.
    A=1/Q(24)-a*hi(4*h*d0)/(4*h)-(1+a)/12
    B=(1+a)**2/(4*h)-(250*a*(1+a)+41*a*a)
    assert A<0 and A+2*max(B,0)/L**2<0
    assert h/144+A/L**2+B/L**4>d0
    tax=Q('5.74')*a*a*hi(h*d0)/L
    assert tax<2*d0 and d0-tax-Q(250,L**4)>1/(64000*m**6)
    print('far min ratio at',S,float((d0-tax-Q(250,L**4))*64000*m**6))
def weak_move():
    # p=r/t >= 1. For 1<=p<=sqrt(2) W/t^4 >= 3/2 p^4-2 p^2+2.
    # For p>=sqrt(2) W/t^4 >= p^4.
    def d(p):
        w=p**4+max(0,2-p*p)**2/2
        return Q('.00099')*110**2*(w/(6*p)-Q(1,4))-Q('2.6')*p+Q('2.66')
    # increasing W/p by differentiation. Grid endpoints pay the linear increment.
    assert min(d(Q(i,1000)) for i in range(1000,2001))>Q('.0026')
    assert Q('.00099')*110**2/6>1
    assert Q('.81')**2*150<Q('98.5')
    assert Q('.0002475')*110**2>Q('2.66')
def bound(s,S,a,A,wide):
    # a <= alpha <= A. For wide, z>=.48. rho bounds 2D for all landing heights.
    rho=1 if S is None else 1-Q(3816,S*S)
    l=hi(1/a)
    w=hi(44/a)
    def d(b):return (b-3)/6+Q('1.17')*l/s
    def U(b):
        inv=Q(25,12) if wide else w/b
        return ((b*b-3*b+3)/6+b*b/264-(45+Q('40.5')*b)*l/(50*s)
                -Q(1000,s*s)/a-Q('.9')*inv/s-Q(1400,s*s)*hi(1+inv**2)/a)
    assert d(Q('2.9'))<0
    # For b>=4 the upper deficit decreases, U'>.8, d'=1/6.
    assert U(Q(4))>Q('.4')
    # U''<=.35. On each .01 cell, use its chord minus .000005.
    # Square positive part against the tangent of v_+^2 at the left value.
    def test():
        b=Q('2.90');u=U(b)
        for j in range(291,401):
            B=Q(j,100);v=U(B);z=max(0,u)
            yield max(rho*d(x)/(2*a)+z*z-2*z*(y-Q('.000005')) for x,y in ((b,u),(B,v)))
            b,u=B,v
    loss=max(test())
    if S is None or wide:
        assert loss<=0,(s,S,a,A,wide,float(loss))
        return Q(0)
    cost=max(0,loss)*A*A*S*S/4000
    assert cost<Q('.0408'),(s,S,a,A,wide,float(cost))
    return cost
def check():
    far(Q('1.4'),150,Q('4e-6'))
    far(Q('1.5'),110,Q('3e-6'))
    weak_move()
    # min alpha .5. split off wide before capping the arrival surplus.
    for s in list(range(150,180,2))+[180]:
        S=(s+2 if s<180 else None)
        intervals=[50,52,54,56,58,60,65,75,150]
        c=max(bound(s,S,Q(a,100),Q(b,100),False) for a,b in zip(intervals,intervals[1:]))
        for a,b in ((50,55),(55,65),(65,150)):
            bound(s,S,Q(a,100),Q(b,100),True)
        print('hidden departure deficit / z^2',s,float(c))
if __name__=='__main__':check()
