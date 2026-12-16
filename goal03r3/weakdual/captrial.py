"""Transfer directly from the T4 instrument to a capped-action target."""
from trialprice import *

@lru_cache(None)
def paritymoment(p,odd):
    terms=(1,3) if odd else (0,2,4)
    a=[R(1)]
    for _ in range(p):
        b=[R(0)]*(len(a)+max(terms))
        for k,v in enumerate(a):
            for j in terms:b[k+j]+=v/factorial(j)
        a=b
    norm=(28*sum(a[k]*ug(k)**k for k in range(0,len(a),2)))**(R(1)/p)
    if not odd:norm+=R(28)**(R(1)/p)*(p-1)*R('.00115')
    return norm*norm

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
    prices=[float(iv.sqrt(x+tail).b) for x in total]
    print('D, even and odd transfer',capvalue,*prices,flush=True)
    return prices
if __name__=='__main__':
    for D in ['.7','.8','.9','1','14']:prices(D)
