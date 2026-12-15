"""Direct interval or rational checks. Independent of the 03R.21/22 libraries."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product,combinations
from functools import lru_cache
from pathlib import Path
import os,json,sys,math
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from mpmath import iv
iv.dps=110
I=iv.mpf
def endpoints(x):
    # Explicitly round away from the interval for the machine-readable report.
    return [math.nextafter(float(x.a),-math.inf),math.nextafter(float(x.b),math.inf)]
def rational(x):
    return I(x.numerator)/x.denominator
def root(x,d):
    return x**(I(1)/d)
def vals(*a):
    return [I(x) for x in a]
count=[6,12,24]
levels=[9,18,45]
wt=vals('.115','.195','.92')
dx=['.010521','.079245','.155744']
dd=['.00105006','.00125120','.00355730']
h=I('.004')
mu2=I('1.631')
N=180224
ks=[0,3,8,20,64]
qcode=[3795,3677,3575,3440,3215]
def geometry():
    K={u:9*sum(a*a for a in u) for u in product(range(-3,4),repeat=3) if sum(a*a for a in u)<=9}
    assert len(K)==123 and max(K.values())==81
    assert [list(K.values()).count(r) for r in levels]==count
    mass=F('2.974')
    assert F(1,84)<1/(81+mass)<1/mass<F('.337')
    assert F('11.1')**2>123
    shifts={}
    for b,s in [('2.974','.469'),('5','.35673'),('10','.26422'),('20','.19469'),('40','.13623'),('100','.07592'),
                ('-86','1.14341'),('-91','.60772'),('-101','.33648')]:
        v=sum(1/(k+F(b))**2 for k in K.values())
        assert v<F(s)**2
        shifts[b]=endpoints(iv.sqrt(rational(v)))
    col=defaultdict(F)
    conv=defaultdict(F)
    for u,a in K.items():
        for v,b in K.items():
            m=tuple(x-y for x,y in zip(u,v))
            n=tuple(x+y for x,y in zip(u,v))
            if a in levels:
                j=levels.index(a)
                col[m]+=F(dd[j])/count[j]/F('.00585856')/(mass+b)
            if a*b and K.get(n,0):
                conv[n]+=F(K[n],a*b*(1 if K.get(m,0) else 2))
    assert max(conv.values())<F('1.529')**2
    assert max(col.values())**3/mass<F('.258')**8
    for a,x,n in zip(levels,dx,count):
        assert F(x)/(8*n)<min(F('.412')**8,F('.101')**8*(a+mass)**4)
    assert F('.258')*F('.469')<min(6*F('.0202'),2*F('.0606'))
    k2=[]
    for beta in [F('.005'),F('.025')]:
        t=1/(4*(F(1,6)-beta))
        alpha=F(1,2)-t/4
        assert alpha>0
        k2.append(t/10000+(t/200)**2/alpha)
        if beta==F('.005'):
            assert alpha*sum(1/(mass+n)**2 for n in K.values())<F('.02487')
    assert k2==[F(3,4400),F(3,2000)] and 81*(k2[1]-k2[0])<F('.066274')
    assert F('.02')*(F('1.529')+F('.5'))==F('.04058')
    # Leading homogeneous competition at large displacements, s^4 m^2 units.
    price=I('.412')**8+I('.00585856')*root(I(123)/6**8,3)
    assert price<I('.3')*I('.025')
    # J's only contractions are the two non-opposite observed legs and a mean.
    a=[1,F('.84'),F('-.61')]
    Q=[mass+l for l in levels]
    J=sum(a[i]*(F('.02')*(sum(levels)-2*levels[i])-F('.824'))/(Q[i-2]*Q[i-1]) for i in range(3))
    assert J==F(4485224640,1506039842303) and J>F('.0029781580234566')
    return dict(inverse_weight_norms=shifts,gradient=endpoints(iv.sqrt(rational(max(conv.values())))),
        leading_price=endpoints(price),leading_credit=.0075,exact_J=str(J),
        uniform=endpoints(root(rational(max(col.values())**3/mass),8)))

def support():
    # A rational support point chosen separately from the floating point iteration.
    y=vals('.3269679','.2223728','.4506593')
    A=vals('.40','.40','.33')
    B=vals('.50','.39','.26')
    u=[k+3 for k in levels]
    eps=[1-x*2/(iv.exp(x)-iv.exp(-x)) for x in [h*abs(81-2*v)/2 for v in u]]
    e=iv.exp(h*81/2)-1
    # Variables D_i^(8/3), X_i^8, normalized shellwise flow power.
    base=[root(a**8,3) for a in A]+[b**8 for b in B]+y
    cost=[I(0) for _ in range(10)]
    def term(v,exponents):
        assert sum(exponents.values())<=24
        m=2*h*v
        for j,p in exponents.items():m*=root(base[j]**p,24)
        for j,p in exponents.items():cost[j]+=m*p/(24*base[j])
        cost[-1]+=m*(24-sum(exponents.values()))/24
    for i,j in combinations(range(3),2):
        k=3-i-j
        d=wt[j]-wt[i]
        b=d*(e/6+eps[j]/2)+wt[i]*(1+e)*eps[i]/2
        def jump(n,m,p):
            return root(I(n),p)*iv.sqrt(h)*(I(4)/15+4*e/35)+h*root(I(m)/count[k],p)*(I(1)/6+e/12)
        term(d/iv.pi+b,{i:9,j:9,k+3:3})
        term(wt[i]*jump(8,10500,4),{i:9,j:9})
        for a,z in [(i,j),(j,i)]:
            v=mu2/count[a]
            term((d/2+b)*iv.sqrt(v),{z:9,k+3:3,a+6:12})
            term(wt[i]*jump(48,170000000,6)*root(v**10*10500/count[a],24),{z:9,a+6:10})
    cost=cost[:6]+[cost[9]+max(t.b for t in cost[6:9])]
    assert all(x<I(v) for x,v in zip(cost,dd+dx+['.00028050']))
    return [endpoints(x) for x in cost]

@lru_cache(None)
def tail(code):
    # Q(x) from integrated Taylor, x<=9.795. Once k>=260 the
    # alternating remainder lies between partial sums 260 and 261.
    x=I(code)/1000
    assert x<I(10) and x>I(0)
    z=-x*x/2
    term=x
    a=I(0)
    for j in range(261):
        a+=term/(2*j+1)
        term*=z/(j+1)
    v=iv.sqrt(2*iv.pi)
    return I([ (I('.5')-a/v).a,(I('.5')-(a+term/523)/v).b ])

def risks():
    probs=[]
    for q,k in zip(qcode,ks):
        p=tail(q)
        s=b=(1-p)**N
        for j in range(k):
            b=b*(N-j)*p/((1-p)*(j+1))
            s+=b
        assert s<iv.exp(-13)
        probs.append(s)
    risk=iv.exp(I('-9.5'))+245*iv.exp(-13)
    assert risk<I('.00063')
    return dict(order_fail=[endpoints(v) for v in probs],union=endpoints(risk))

def movie():
    x=vals(*dx)
    C=2*iv.sqrt(mu2*sum(wt[i]**2/count[i]/root(x[i-1]*x[i-2],4) for i in range(3)))
    Fmax=root(C**4,3)
    B=[root(Fmax/u,8) for u in x]
    nu=I('.001')
    # Noise moments |X+eta|^8, independent circular Gaussian eta.
    leg=[root(b**8+16*b**6*nu+72*b**4*nu**2+96*b*b*nu**3+24*nu**4,8) for b in B]
    inc=[root(I(8),4)*iv.sqrt(h+nu)+h*root(I(10500)/n,4) for n in count]
    high=[root(I(48),6)*iv.sqrt(h+nu)+h*root(I(170000000)/n,6) for n in count]
    half=[root(u*v**3,4) for u,v in zip(inc,high)]
    a=[]
    for s,w in zip((12,21,48),wt):
        v=81-s
        a.append(w*h*(v-s)/(iv.exp(-h*s)-iv.exp(-h*v)))
    val=sum(abs(sum(a)-2*a[i])*leg[i-1]*leg[i-2]*inc[i]+a[i]*leg[i]*half[i-1]*half[i-2] for i in range(3))**2
    assert val<I('.94223')
    return val

def certify(path):
    data=np.load(path)
    b=data['cap']
    r=data['rank']
    assert b.shape==(N,) and (b>=0).all() and (b<=2).all()
    assert r.shape==(49,5) and np.isfinite(r).all() and (r>0).all()
    def ceil(x):
        p,d=float(x).as_integer_ratio()
        return -((-p<<36)//d)
    nums=list(map(ceil,b))
    first=I(sum(nums))/(N*2**36)
    second=I(sum(x*x for x in nums))/(N*2**72)
    cap=first+second+I('23.75')/N
    x0=float(r[-1,0])
    assert x0>=2
    bounds=[(float(row[i]),tail(q+125*j).b) for j,row in enumerate(r[:-1],1) for i,q in enumerate(qcode)]
    cuts=sorted({2.,x0,*[a for a,_ in bounds if 2<a<x0]})
    finite=I(0)
    for start,end in zip(cuts,cuts[1:]):
        p=min([(cap/2).b]+[v for a,v in bounds if a<=start])
        finite+=(I(end)-I(start))*p
    z=I('9.795')
    far=I(x0)*16*iv.exp(-z*z/2)/(6*z*(z-I('2.5'))*iv.sqrt(2*iv.pi))
    loss=cap+finite+far
    lower=I('.0029781580234566')-loss-I('.00028050')
    var=movie()
    kl=2*(h*max(I(0),lower.a))**2/var
    return dict(name=path.name,**{k:endpoints(v) for k,v in dict(first=first,second=second,
       cap=cap,finite=finite,far=far,loss=loss,lower=lower,mean=lower*h,M2=var,KL=kl).items()})

if __name__=='__main__':
    basic=dict(geometry=geometry(),support=support(),risk=risks(),camera_second=endpoints(movie()))
    report=[certify(Path(f)) for f in sys.argv[1:]]
    print(json.dumps(dict(basic=basic,prices=report),indent=2))
