"""One-sided simultaneous upper tests for two time-averaged tail integrals."""
from parallel import *
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
from functools import lru_cache
# The 450-term normal interval is as in ../bridge_tail/price.py.
@lru_cache(None)
def qfun(x):
    assert 0<=x<=13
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
def certify(k):
    p=betaincinv(k,N+1-k,1-np.exp(-Lrisk))
    with localcontext() as c:
        c.prec=90
        u=D(int(1e13*p)+2)/D(10**13)
        term=(1-u)**N
        total=term
        for j in range(1,k):
            term*=u*(N-j+1)/((1-u)*j)
            total+=term
        assert total+D('1e-55')<D(-Lrisk).exp()
        print('rank, p, risk',k,float(u),float(total))
        return u
@lru_cache(None)
def shift(k,b):
    with localcontext() as c:
        c.prec=90
        u=certify(k)*D(float(b*b)).exp()+D('1e-60')
        assert 0<u<D('.5')
        q=F(int(-ndtri(float(u))*10**6)-1,10**6)
        assert qfun(q)[0]>=F(u)
        return q
@lru_cache(None)
def far(p):
    with localcontext() as c:
        c.prec=90
        r=D('3.53')*D(p.numerator)/D(p.denominator)
        v=min(D(val)**2*r**(D(m-2)/m) for m,val in [(8,'3.78'),(10,'8.08'),(12,'18.53')])
        return F(v+D('3e-22'))
def prices(top):
    assert top.shape==(len(ranks),2,len(grids))
    out=[]
    for col in range(2):
        points=[]
        for i,k in enumerate(ranks):
            for j,(t,b) in enumerate(grids):
                v=F(float(top[i,col,j]))
                q=shift(int(k),float(b))
                a=qfun(q+F(float(t)))[1]
                points.append((v,a,(float(t),float(b),int(k))))
        total=last=F(0)
        best=(F(1000),)
        cur=F(1)
        for v,p,index in sorted(points):
            total+=(v-last)*cur
            last=v
            if p<cur:
                cur=p
                tail=far(p)
                a=(total+tail,index,float(v),float(p),float(total),float(tail))
                if a<best:best=a
        assert len(best)>1
        out.append(best[0])
        print('column, upper, (t,b,k), cutoff, prob, area, far',col,float(best[0]),*best[1:])
    print('failure',len(grids)*2*len(ranks)*np.exp(-Lrisk))
    return out
if __name__=='__main__':
    if '--test' in sys.argv:
        top=np.zeros((len(ranks),2,len(grids)))
    else:
        top=np.load(here/'upper.npz')['top']
    prices(top)
