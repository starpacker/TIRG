"""Exact binary posterior family. A limitation on scalar certificates, not on the MH model."""
from mpmath import iv
iv.dps=50
R=iv.mpf
def js(x):return ((1+x)*iv.log(1+x)+(1-x)*iv.log(1-x))/2
def kl(x):return x*iv.log((1+x)/(1-x))
def delta(x):return 1-iv.sqrt(1-x*x)
def bound():
    x=R('.02198')
    assert x/2+x**2/12+x**3/30>R('.00185556')+R('.009173132')
    b=R('.125')
    z=R('.003')
    assert js(b+z)<R('.009173132')
    assert delta(b+z)<R('.02822')
    assert kl(b-z)>R('.0299')
    assert kl(z)<R('.000019')
    assert iv.log((1+b+z)/(1-b-z))<R('.26')
    a=R('.05')
    assert delta(a)<R('.00185556')
    print('B: upper on projection, JS, delta, large KL lower, small KL upper',x,js(b+z).b,delta(b+z).b,kl(b-z).a,kl(z).b)
    print('A: delta and KL',delta(a),kl(a))
    print('B: remaining Q and implied contribution to R ambiguity',b*b,2*iv.log(kl(b-z)/kl(z)))
    # Convex support plane on each side of |u|=.25.
    q=R('.25')
    beta=2*q-q*q
    assert beta==R('.4375')
    for w in (-1,1):
        for t in (-1,1):
            for j in (0,b):
                u=z*w+j*t
                assert abs(u)<R('.13')
                assert (1+u)+(1-u)>R('1.999')
if __name__=='__main__':bound()
