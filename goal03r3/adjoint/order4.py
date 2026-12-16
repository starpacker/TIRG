"""Uniform cost of replacing the likelihood by its T4 Hermite projection."""
from cap import *
def price(D):
    powers=range(8,44,2)
    moment={p:boundw(p)**2 for p in powers}
    moment[2]=1+2*(28*u(6)**6)**(R(1)/3)+7*u(4)**4
    if D is None:D=F(14)
    def delta(t):
        s=rr(t)/32
        c=rr(min(D,t))/32
        z=iv.exp(c)-1
        for j in range(1,5):
            z+=(s**j-2*iv.sqrt(s*c)**j)/prod(range(1,j+1))
        return z
    s=R(0)
    t=F(0)
    levels=[(F('.27'),F('.27')),(F('1.2'),F('.005')),(F('3'),F('.02')),(F('6'),F('.1')),(F(14),F('.5'))]
    for top,step0 in levels:
        while t<top:
            y=min(top,t+step0)
            pi=prob(t)
            z=min((val*pi**(1-R(2)/p)).b for p,val in moment.items())
            s+=z*(delta(y)-delta(t))
            t=y
    far=2*prob(t)**(R(4)/5)*iv.exp(R('2.172')/5)*norm_w(10)**2
    print('D, w2, main square, far square, total L2',D,*(float(x.b) for x in (moment[2],s,far,iv.sqrt(s+far))),flush=True)
    return iv.sqrt(s+far)
if __name__=='__main__':
    checks()
    assert price(None)<R('9e-7')
    assert price(F('.8'))<R('5.5e-6')
