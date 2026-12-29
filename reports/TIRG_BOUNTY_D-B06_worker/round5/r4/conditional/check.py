"""Standalone rational interval checks for CONDITIONAL_ZH.md. No trajectory data."""
from fractions import Fraction as F
from math import isqrt, factorial
S = 10**12
pi_low = F("3.14159")
n = F("4.189")
c = F(1,18)-F(".0972")/16
def up(x):
    assert x>=0
    return F(isqrt(x*S*S//1)+1,S)
def show(x):
    return x*10**6//1

def sums(cap, M):
    a=g=0
    for i in range(1,M+1):
        h=F(9*i*i,M*M)
        v=4*pi_low*(i**3-(i-1)**3)/(3*M**3*cap(h))
        a+=v*S//1
        g+=v*(i-1)**2*S//(M*M)
    return F(a,S),F(g,S)

def path(t, data):
    g=0
    assert F(1,18)-F(".0972")*15/108>F(".042")
    assert (sum(F(20**k, factorial(k)) for k in range(22))>2000001)
    for u,v,b,amin in data:
        Z=F(u);Q=F(v)
        zmargin=8*g+c*Z*Z-n-t*Z
        qmargin=F(".042")*Q**2/Z-t*Q-3*n*Z
        assert min(zmargin,qmargin,2*c*Z-t,2*F(".042")*Q/Z-t)>0
        def cap(h):
            B=h*h+t*t+h*(F(1,3)+F(".0144"))*Z+Q/36
            assert B>F("2")**2
            return (h+Z/6+F("1.000001")*up(B))/2
        a,g=sums(cap,512)
        print("path",Z,Q,*(show(s) for s in [zmargin,qmargin,a,g]))
        assert g>F(b) and a>F(amin)
        g=F(b)
    assert F(".707")/6-F(".10")>F(".017")
    assert F(".707")/6-F(".115")>F(".002")

def feedback(t,U,M):
    Z=6*(t+U)
    gu=(n+t*t/(4*c))/8
    j=g=0
    for _ in range(5):
        u=min(9*t,Z)
        assert j<Z
        Y=(18*n+18*t*u-u*u-(162-F("5.613")*up(Z-j))*g)/(1-F(".01215"))
        assert Y>0
        j,g=sums(lambda h: (h+U+up((h+U)**2+Y/36+F(".0432")*h*gu))/2,M)
    return j,g,Y

def check_lambda(t,L):
    j,g,Y=feedback(t,L,1024)
    d=6*(t+L)-j
    B=9*t-F(3,2)*j
    assert B>=0 and d>0 and Y>=F(4,3)*max((9*L)**2,B**2)
    gap=(F("5.6118")*g)**2-d*(Y+4*max((9*L-d)**2,(B-d/2)**2))
    assert gap>0
    print("Lambda",t,L,*(show(s) for s in [j,g,gap]))

def static(t,L,threshold):
    check_lambda(t,L)
    points=sorted({L,F(".11"),F(".12"),F(".16"),F(".2"),F(".3"),F(".45"),F(".7")})
    for l,u in zip(points,points[1:]):
        if l<L: continue
        a=feedback(t,u,512)[0]
        d=-3*t/4+l/4+a/8
        print("static",t,l,u,show(a),show(d))
        assert d>threshold
    assert -3*t/4+points[-1]/4>threshold

if __name__=="__main__":
    print("Displayed integer bounds are floors after multiplying by 10^6.")
    print("path: Z,Q, margins Z and Q, floors for A and G")
    path(F(".21"),[('12','250','.31','.629'),('8.6','180','.33','.698'),('8.2','170','.34','.707')])
    print("path: additional mass depth 1")
    path(F(1),[('24','800','.244','.464')])
    assert F("5.6118")*F(".244")>F("1.369")
    print("Lambda: mass depth, L, J, g*, strict gap")
    print("static: mass depth, Lambda interval left and right, EA and D floors")
    static(F(".2"),F(".1"),F(".011"))
    static(F(".21"),F(".09"),F(".002"))

