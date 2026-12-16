"""Confidence quantile transfer and integrated prices, including optional refinements."""
from longrun import *
from decimal import Decimal as D,localcontext
from fractions import Fraction as F
from functools import lru_cache
from mstat import bounds as mbounds

@lru_cache(None)
def qfun(x):
    """Enclose Q(x) by the 450 term series used by bridge_tail/price.py."""
    if x<0:
        a,b=qfun(-x)
        return 1-b,1-a
    if x>13:return F(0),qfun(F(13))[1]
    with localcontext() as c:
        c.prec=140
        z=D(x.numerator)/D(x.denominator)
        a=b=z
        for j in range(1,451):
            a*=-z*z/(2*j)
            b+=a/(2*j+1)
        assert abs(a)<D('1e-110')
        pi=D('3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651')
        value=D('.5')-b/(2*pi).sqrt()
        assert value>D('1e-41')
        return F(value-D('1e-80')),F(value+D('1e-80'))

@lru_cache(None)
def binomial(k,L):
    guess=betaincinv(k,N+1-k,1-np.exp(-L))
    with localcontext() as c:
        c.prec=90
        u=D(int(1e12*guess)+4)/D(10**12)
        term=(1-u)**N
        total=term
        for j in range(1,k):
            term*=u*(N-j+1)/((1-u)*j)
            total+=term
        assert total+D('1e-55')<D(-L).exp()
        return u

@lru_cache(None)
def enlarge(k,b,supp):
    with localcontext() as c:
        c.prec=90
        p=binomial(k,18 if supp else 17)*D(float(b*b)).exp()+D('1e-60')
        if supp:p/=D('.908')
        assert 0<p<D('.5')
        q=F(int(-ndtri(float(p))*10**6)-1,10**6)
        assert qfun(q)[0]>=F(p)
        return q

def monotone(points):
    y=[];p=F(1)
    for x,v in sorted(points):
        if v<p:
            y.append((x,v))
            p=v
    return y

def mass(points,g):
    # finite upper stochastic measure, remainder at infinity
    y=F(0);p=F(1)
    for x,v in points:
        y+=(p-v)*g(x)
        p=v
    return y+p

def mcurve(top,usebulk=True):
    pts=mbounds() if usebulk else []
    vals=top[:,-len(ms):]
    for j,k in enumerate(ranks):
        q=enlarge(int(k),0.,False)
        for i,t in enumerate(ms):
            v=F(float(vals[j,i]))
            pts.append((v,qfun(q+F(float(t)))[1]))
    return monotone(pts)

def rdown(x):return F((x*400).numerator//(x*400).denominator,400)
def rup(x):return -rdown(-x)

def transport(curve):
    candidates=[]
    # Enclose Q arguments by a monotone .0025 grid.
    for j in list(range(5,41))+list(range(42,101,2))+list(range(105,301,5)):
        t=F(j,10)
        with localcontext() as c:
            c.prec=80
            z=(D(j)/10).exp()
            lo=F(z-D('1e-60'));hi=F(z+D('1e-60'))
        def tilt(m):
            if m==0:return F(0)
            a=qfun(rdown(t/m-m/2))[1]
            b=qfun(rup(t/m+m/2))[0]
            return min(F(1),a-lo*b)
        candidates.append((hi,mass(curve,tilt)))
    @lru_cache(None)
    def target(p):
        return min([F(1)]+[a*p+b for a,b in candidates])
    return target

@lru_cache(None)
def far(p):
    with localcontext() as c:
        c.prec=80
        q=D('3.53')*D(p.numerator)/D(p.denominator)
        v=min(D(z)**2*q**(D(m-2)/m) for m,z in [(8,'55.04'),(10,'157.94'),(12,'518.49')])
        return F(v+D('2.24e-21'))

@lru_cache(None)
def optimize_raw(k,b,t,supp):
    # No new statistical event. Re-use the upper bound on P(V(t,b)>v)
    # as an upper bound for P(V(st,sb)>v), since scale t/b is fixed.
    p=float(binomial(k,18 if supp else 17))/(.908 if supp else 1.)
    x=np.arange(1,33)/32
    j=int(np.argmax(t*x-ndtri(p*np.exp((b*x)**2))))+1
    q=enlarge(k,b*j/32,supp)
    return qfun(q+F(float(t))*F(j,32))[1]

def points(top,change,supp,j,layer):
    p=[]
    tests=top[:,:4*len(grids)].reshape(len(ranks),2,2,len(grids))
    for i,k in enumerate(ranks):
        for l,(t,b) in enumerate(grids):
            v=qfun(enlarge(int(k),float(b),supp)+F(float(t)))[1]
            for a in [0,1]:
                if a and change is None:continue
                x=F(float(tests[i,a,j,l]))
                level=qfun(F(int(layer[a][i,l]),1000))[1]
                y=change(min(level,v,optimize_raw(int(k),float(b),float(t),supp))) if a else min(level,v)
                p.append((x,y,(int(supp),a,float(t),float(b),int(k))))
    return p
def costs(top,supp=None,usebulk=True):
    from layers import layers
    curve=mcurve(top,usebulk)
    tr=transport(curve)
    raw=[layers(curve),layers(None)]
    if supp is not None:extra=[layers(curve,True),layers(None,True)]
    for k in range(5,18,2):
        p=F(1,10**k)
        print('transport',k,float(tr(p)/p))
    out=[]
    for j in range(2):
        P=points(top,tr,False,j,raw)
        if supp is not None:P+=points(supp,tr,True,j,extra)
        total=last=F(0)
        best=(F(1000),)
        cur=F(1)
        for v,p,index in sorted(P):
            total+=(v-last)*cur
            last=v
            if p<cur:
                cur=p
                tail=far(p)
                row=(total+tail,index,float(v),float(p),float(total),float(tail))
                if row<best:best=row
        assert len(best)>1
        out.append(best[0])
        print('column, upper, (supp,likelihood,t,b,k), cutoff, prob, area, far',j,float(best[0]),*best[1:])
    print('failure',8008*np.exp(-17)+7616*np.exp(-18)+2*np.exp(-9)+32*np.exp(-13))
    return out
if __name__=='__main__':
    if '--test' in sys.argv:
        top=np.zeros((len(ranks),cols))
        top[:,-len(ms):]=.32+ms*.8
        costs(top,usebulk=False)
    else:
        F0=here/'supplement.npz'
        s=np.load(F0)['top'] if F0.exists() else None
        costs(np.load(here/'upper.npz')['top'],s,(here/'m_counts.npz').exists())
