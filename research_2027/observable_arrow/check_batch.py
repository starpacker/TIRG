"""Exact binomial product check for a lossy statistic from a rotating OU site."""
from math import exp,pi,cos,sin,asin,lgamma,log,log2,fsum

# Each trial uses one plus and one minus setting. Quantize sign(Y Z).
def event_probs(rate,b,h,varnoise):
    amp=exp(-rate*h)/(1+varnoise)
    return tuple(.5+asin(amp*cos(b*h-d*pi/6))/pi for d in (1,-1))


def binomial(n,p):
    w=[exp(lgamma(n+1)-lgamma(i+1)-lgamma(n-i+1)+i*log(p)+(n-i)*log(1-p))
       for i in range(n+1)]
    assert abs(sum(w)-1)<2.e-11
    return w


def mix(p,q,r):
    return [(1-r)*x+r*y for x,y in zip(p,q)]


def product(n,p,q):
    x=binomial(n,p)
    y=binomial(n,q)
    return [a*b for a in x for b in y]


def risk(P,Q):
    return .5*fsum(min(p,q) for p,q in zip(P,Q))


def information(P,Q):
    def term(x,y):
        return x*log2(2*x/(x+y)) if x and 2*x/(x+y) else 0.
    return .5*fsum(term(p,q)+term(q,p) for p,q in zip(P,Q))


if __name__=="__main__":
    p,q=event_probs(.7,.9,.9,.16)
    assert p>q and event_probs(.7,-.9,.9,.16)==(q,p)
    r=.1
    cap=1+r*log2(r)+(1-r)*log2(1-r)
    print("records calibrated shared_10pct per_trial_10pct no_bit mutual_bits")
    for n in (1,4,16,64,256,512):
        P,Q=product(n,p,q),product(n,q,p)
        A,B=mix(P,Q,r),mix(Q,P,r)
        U,V=mix(P,Q,.5),mix(Q,P,.5)
        assert U==V and abs(risk(U,V)-.5)<1.e-11
        eps=risk(P,Q)
        err=risk(A,B)
        I=information(A,B)
        assert abs(err-r-(1-2*r)*eps)<1.e-11 and I<=cap+1.e-10
        u,v=mix([p,q],[q,p],r)
        separate=risk(product(n,u,v),product(n,v,u))
        print(2*n,*(f"{x:.8f}" for x in (eps,err,separate,risk(U,V),I)))
    assert abs(err-r)<.001 and abs(I-cap)<.001 and separate<.003
    print("PASS: one shared bit vs per-trial calibration, information ceiling")
