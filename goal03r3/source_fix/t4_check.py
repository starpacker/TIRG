"""Re-price every action-dependent constant used in the weak residual."""
import rebase
cal=rebase.install()
rebase.add('weakdual')
import farnew
from captrial import *
assert prob(F('.7'))<R('2e-8')
assert cal.c18 is cap.c18

def prices(capvalue):
    capvalue=F(capvalue)
    def delta(t):
        x=rr(t)/32
        c=rr(min(t,capvalue))/32
        # Sum squared differences of like Hermite coefficients.
        result=[(iv.exp(c)+iv.exp(-c))/2-1,(iv.exp(c)-iv.exp(-c))/2]
        for j in range(1,5):result[j%2]+=(x**j-2*iv.sqrt(c*x)**j)/factorial(j)
        return result
    bounds=[{p:paritymoment(p,k) for p in range(4,26,2)} for k in range(2)]
    for b in bounds:b[2]=min(v.b for v in b.values())
    t=F(0);total=[R(0),R(0)]
    for stop,step in [(F('.27'),F('.27')),(F('1.2'),F('.005')),(F('3'),F('.02')),(F('6'),F('.1')),(F(14),F('.5'))]:
        while t<stop:
            y=min(stop,t+step)
            pr=prob(t)
            z=[min((v*pr**(1-R(2)/p)).b for p,v in b.items()) for b in bounds]
            inc=[a-b for a,b in zip(delta(y),delta(t))]
            for i in range(2):
                total[i]+=sum(inc[k]*z[k^i] for k in range(2))
            t=y
    bare=sum(bareu(10*i)**i/factorial(i) for i in range(1,5))+1+R('.0011')+9*R('.002')
    # For t>D all squared differences together are at most exp(t/32).
    tail=prob(t)**R('.8')*iv.exp(R('2.172')/5)*bare*bare
    return [iv.sqrt(x+tail).b for x in total]

def certify():
    iv.dps=45
    print('p(B>.7)',prob(F('.7')),flush=True)
    for d,L in {'.7':(14240,18650),'.8':(8440,11130),'.9':(5126,6847),
                '1':(3191,4345),'14':(495,955)}.items():
        v=prices(d)
        print('one-step caps D, even odd RMS',d,*v,flush=True)
        assert all(x<R(y)/10**9 for x,y in zip(v,L))
    old=farnew.old
    old.exponent=farnew.compute
    assert not old.globalforce
    for p,T in zip((8,10,12),('55.04','157.94','518.49')):
        assert farnew.price_new(p)<R(T)
    old.globalforce=True
    for f in (old.product,farnew.compute,old.polyk,old.force):f.cache_clear()
    b=farnew.price_new(4)
    outer=b**2*iv.sqrt(2*prob(F(14)))
    print('far cost',outer.b,flush=True)
    assert outer<R('2.24e-21')
    rebase.guard()

if __name__=='__main__':certify()
