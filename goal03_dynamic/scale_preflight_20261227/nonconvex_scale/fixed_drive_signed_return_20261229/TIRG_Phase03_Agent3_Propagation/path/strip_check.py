"""Independent exponential-input cross-check of derivative signs, including resonance."""
from filter import *
import mpmath as mp
mp.mp.dps=52
def number(x):return mp.mpf(x.numerator)/x.denominator
for k in (30,50,70,100):
    z=number(Q(k,250))
    w=[number((a.l+a.h)/2) for a in weights(Q(k,250))]
    def H(t):
        return sum(v*(r*mp.sinh(r)-2*mp.cosh(r)+2)/(2*z**4)
                   for i,v in enumerate(w,1) if i>t for r in [z*(i-t)])
    def L(a,j=0):
        return mp.quad(lambda t:t**j*H(t)*mp.exp(-a*t),[0,1,2,3,4])
    assert abs(H(0))<mp.mpf('1e-33')
    assert abs(L(0)-sum(i*v for i,v in enumerate(w,1))/z**4)<mp.mpf('1e-33')
    for a,b in [(z,z),(z,2*z),(z/2,3*z),(2*z,2*z),(mp.mpf('0.013'),mp.mpf(2))]:
        def f(t):
            return -2/(a+b)*(t*mp.exp(-a*t) if a==b else (mp.exp(-a*t)-mp.exp(-b*t))/(b-a))
        R=2-sum(v*f(i) for i,v in enumerate(w,1))
        u,v=L(a),L(b)
        T=(u+v)/(a+b)-(L(a,1) if a==b else (u-v)/(b-a))
        A,B=a*a-z*z,b*b-z*z
        assert abs(R-(T*A*B+2*a*A*u+2*b*B*v))<mp.mpf('1e-33')
    print("PASS five exponential pairs, omega",k)
