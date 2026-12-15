"""Single actual MH step from passive Gibbs. No proposals sampled."""
from itertools import product
from fractions import Fraction as Q
from mpmath import iv
iv.dps=36
R=iv.mpf
sqrt=iv.sqrt
def v(x):return R(x.numerator)/x.denominator
def fixed():
    modes={a:9*sum(x*x for x in a) for a in product(range(-3,4),repeat=3) if sum(x*x for x in a)<=9}
    abc=[(1,0,0),(1,1,0),(-2,-1,0)]
    def var(t):return Q(1,2+modes[t])
    def coef(t,u):return Q(modes[t]+modes[u]-modes[add(t,u)],100)
    def add(t,u):return tuple(a+b for a,b in zip(t,u))
    def neg(t):return tuple(-x for x in t)
    def D(t,i):
        j=add(t,neg(i))
        if j not in modes:return Q()
        return (2*coef(i,j))**2*var(j)
    def f2(i):
        return sum(D(i,t)*var(t)/2 for t in modes)
    def partial(i,j):return D(i,j)+D(i,neg(j))
    def xF(i,k):return var(i)*(f2(k)+var(i)*partial(k,i))
    assert sum(Q(1,1+t) for t in modes.values())<Q('4.168')
    f=[sqrt(v(f2(t))) for t in abc]
    q=[R(modes[t]+1) for t in abc]
    K=[modes[t] for t in abc]
    a=R('1.875')**2
    # S exp(S/2-S²/24) has maximum at 3+sqrt(21)
    p=3+sqrt(R(21))
    assert p*iv.exp(p/2-p**2/24)/R('1.27615')<25
    h=R('.001')
    eta=list(map(R,['1','.84','-.61']))
    w=list(map(R,['-.115','-.195','-.92']))
    S3=R(15)**(1/R(3))*R('4.168')
    # Complex real-field Gaussian moment upper
    x6=[R(15)**(1/R(6))/sqrt(r) for r in q]
    g6=[sqrt(5*(r+S3/2)) for r in q]
    # (Z²-1)/sqrt(2) has sixth moment 755
    f6=[R(755)**(1/R(6))*x for x in f]
    M=R(0)
    mu=R(0)
    Gnoise=Fnoise=GG=FF=R(0)
    A2=B2=R(0)
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        N=(6,12,24)
        A2+=eta[i]**2/(24*q[j]*q[k])
        B2+=w[i]**2/(24*q[i])
        GG+=abs(w[i])*x6[i]*g6[j]*g6[k]
        FF+=abs(w[i])*R('1.875')*x6[i]*f6[j]*f6[k]
        for j,k in [(j,k),(k,j)]:
            xf=v(xF(abc[i],abc[k]))
            di=v(partial(abc[k],abc[j]))
            M+=abs(w[i])*sqrt((a*q[j]+R('12.5'))*xf+a*2*v(var(abc[i]))*di)
            c=R('.02')*(K[i]+K[j]-K[k])
            mu+=min(0,w[i]*c)/q[i]
            # Distinct innovation indices k or j group across each shell
            Gnoise+=abs(w[i])*sqrt((q[j]+S3*sqrt(3)/2)/q[i]/N[k])
            Fnoise+=abs(w[i])*sqrt(a*xf/N[j])
    sd=sqrt(2*h)
    print('mu lower, M, Gnoise, Fnoise, GG, FF',*(float(x.b) for x in [mu,M,Gnoise,Fnoise,GG,FF]))
    fR=sqrt(R('.0030301')**2+R('.0029416')**2)
    # use 18 upper E f² separately (variance cap there is via subtracting lower mean²)
    assert fR**2>R('2.271986e-5')/R('1.273945')
    price=sqrt(R('.008767'))*sqrt((fR+h*M)**2+2*h*Fnoise**2)
    center=R('.0029416')+h*mu-price
    guard=sqrt((h*(R('.0027865')+fR)+h*h*(GG+FF+M))**2
               +2*h*(sqrt(A2)+h*(Gnoise+Fnoise))**2
               +4*h*h*B2)
    print('W noise A,B',float((sd*sqrt(A2)).b),float((2*h*sqrt(B2)).b))
    print('rejection price, center lower, W upper, required log RMS',float(price.b),float(center.a),float(guard.b),float((h*center/guard).a))
    return center,guard
def check():
    center,guard=fixed()
    margin=center-R('1.82')*guard
    assert center>R('.0023729') and guard<R('.00066209') and margin>R('.00116789')
    print('one-step mean divided by h lower after gate shift',float(margin.a))
    return margin
if __name__=='__main__':check()
