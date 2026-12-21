"""Direct fractional joint costs with the archived Gaussian table, no resampling."""
import sys,os,json
for variable in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[variable]='1'
from math import factorial,ceil
from hashlib import sha256
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'review'))
import audit as a
from audit import down,up,lb,ub,np,n,mass,eps,slope

ks=[0,1,3,5,8,12,20,32,48,64,96,160,240,360,500,800,1200,1600,2200,3200,
    4000,5600,8000,11000,16000,23000,30000,40000,50000,65000,80000,95000,110000,
    120000,135000,150000,160000]
qs=[36558,35769,35209,34838,34418,33987,33345,32650,31966,31433,30613,29468,28471,
    27395,26466,25045,23729,22742,21593,20160,19261,17833,16211,14653,12658,10515,
    8775,6676,4841,2354,10,-2331,-4807,-6628,-9889,-14831,-24330]
pilot_k=[0,3,8,20,64,160,360,800,1600,4000,8000,16000,30000,50000,80000,120000,150000]
times=list(range(49))+list(range(50,81,2))+list(range(84,129,4))
orders=[F(4),F(24,5),F(120,19),F(8)]
rate=F('.23')
shift=F('.1')


@lru_cache(None)
def prob(x):
    """Two rational bounds on P(N(0,1)>x)."""
    if x<0:
        lo,hi=prob(-x)
        return 1-hi,1-lo
    if x>4:
        return F(),min(F(1),a.density_upper(x)/x)
    h=F()
    y=x
    for i in range(80):
        h+=y/(2*i+1)
        y*=-x*x/(2*(i+1))
    # 80 terms end negative. The terms decrease from the 9th on.
    lo=F(1,2)-(h+y/161)/a.dlo
    hi=F(1,2)-h/a.dhi
    assert 0<lo<=hi<=F(1,2)
    return lo,hi


def risk():
    a.constants()
    for k,q in zip(ks,qs,strict=True):
        v=F((prob(F(q,10000))[0]*n*10**6)//1,10**6)
        # The Chernoff exponent v-k-k log(v/k) exceeds 20.
        assert v>k
        if k:
            z=(v-k)/(v+k)
            log=2*sum(z**i/i for i in range(1,120,2))+2*z**121/(121*(1-z*z))
            v-=k*(1+log)
        assert v>20
    assert set(pilot_k)<=set(ks)
    old=3*3*16*len(pilot_k)
    new=len(orders)*(len(times)+1)*len(ks)
    assert (old+new)/sum(F(20**i,factorial(i)) for i in range(100))<F('.00003')
    return dict(pilot=old,main=new,added_conditional_failure_upper='0.00003',
                pilot_k=pilot_k,pilot_orders=[4,6,8],pilot_b=['.005','.024','.03'],
                pilot_t='0,.25,...,3.75',exponent_lower=20)


def intpow(x,n):
    # Evaluate a positive integer power using only n-1 products with multiplicity.
    if n==1:
        return x
    t=intpow(x,n//2)
    y=t*t
    return y*x if n%2 else y


def cap(p,b,A,H):
    # The radical is just a proposal. Certify the positive root bound by signs.
    i,j=p.numerator,p.denominator
    B=(i+2*j)*b
    r=i*A
    z=(np.sqrt(r*r+4*float(B)*(i-2*j)*H)-r)/(2*float(B))*(1+1e-8)
    assert z.min()>0 and H.min()>0
    assert (down(z*down(down(lb(B)*z)+down(i*A)))>=up((i-2*j)*H)).all()
    h=p/2-1
    if h.denominator==1:
        power=z
        for _ in range(h.numerator-1):
            power=up(power*z)
    else:
        power=z**float(h)*(1+1e-10)
        # Each plain positive product has relative error <= 2^-52 here.
        # Every integer power has <= 41 products with multiplicity.
        assert max(h.numerator,h.denominator)<=42
        left=intpow(power,h.denominator)
        right=intpow(z,h.numerator)
        assert min(power.min(),z.min())>1e-7 and max(power.max(),z.max())<1e15
        assert min(left.min(),right.min())>1e-280 and max(left.max(),right.max())<1e280
        assert (left>right*(1+1e-12)).all()
    return up(power*up(ub(2/(p*rate))*up(H+up(up(ub(b)*z)*z))))


def row(X,Y,j):
    far=j<0
    t=F(8) if far else F(j,16)
    def poly(cols):
        x=Y[cols[-1]]
        for i in reversed(cols[:-1]):
            x=up(Y[i]+up(float(t)*x)) if t else Y[i]
        return x
    D=poly(range(7,13))
    D2=up(D*D)
    hs=poly((13,14,15))
    op=poly((6,14,15))
    N2=up(hs*hs)
    n2=up(op*op)
    strong=0<t<=5 or far
    b=F('.03' if strong else '.005')
    loss=F('.119') if strong else F()
    if t:
        f=down(X[18]-ub(eps+slope*t+loss))
        u=-1+loss*mass+(slope*mass-F('.04'))*t
    else:
        f=down(X[16]-ub(eps))
        u=F()
    if far:
        choices=[(lb(-2-F('.011')*84-rate*(81+shift)),up(21*D2))]
    else:
        v=down(f-ub(rate))
        assert v.min()>0
        choices=[]
        for d in (F(),F('.31'),F('.53')):
            left=down(lb(d)*v)
            if not d:
                left=np.zeros_like(v)
            delta=down(v-left)
            A=down(down(lb(mass)*left)+lb(u+rate*(mass-shift)))
            assert delta.min()>0
            choices.append((A,up(D2/down(4*delta))))
    for p in orders:
        C=up(N2+up(ub(p-2)*n2))
        cost=np.inf
        for A,U in choices:
            cost=np.minimum(cost,cap(p,b,A,up(C+U)))
        assert cost.min()>0 and np.isfinite(cost).all()
        vals=-np.partition(-cost,ks)[ks]
        yield p,[ceil(F(float(z))*10**15) for z in vals]


def integrated(p,rows):
    # Integrate the survival staircase. Round probabilities out before sorting.
    B=F(rows[-1][0],10**15)
    assert all(B>=F(x,10**15)>0 for row in rows[:-1] for x in row)
    pairs=[(F(ceil(prob(F(q,10000)+F(j,16))[1]*10**44),10**44),F(z,10**15))
           for j,row in zip(times,rows[:-1],strict=True) for q,z in zip(qs,row,strict=True)]
    level=B
    prev=val=F()
    for r,z in sorted(pairs+[(F(1),B)]):
        val+=level*(r-prev)
        prev=r
        level=min(level,z)
    c=2*p+4
    L=8+F(qs[0],10000)
    tail=c*B*a.density_upper(L)/(L*(8*L-c+1))
    def upper(x,d):
        return str(F(ceil(x*10**d),10**d))
    return dict(integral=upper(val,15),tail=upper(tail,25),cost=upper(val+tail,12))


def report():
    assert __debug__
    info=risk()
    src=here.parents[1]/'goal03r21'/'static.npy'
    assert sha256(src.read_bytes()).hexdigest()=='73b9b76ecb342657418d1a127586a0ad92937d76473718a4a3f1c1f9cfb6ecbf'
    X=np.ascontiguousarray(np.load(src,allow_pickle=False).T)
    assert X.shape==(19,n) and X.dtype==np.float64 and np.min(X[6:16])>0
    assert down(np.min(X[18])-ub(eps+F('.119')))>ub(F('.479'))
    Y=up(X+ub(eps))
    ranks={p:[] for p in orders}
    for j in times+[-1]:
        for p,v in row(X,Y,j):
            ranks[p].append(v)
    bounds={str(p):integrated(p,ranks[p]) for p in orders}
    return dict(risk=info,rate=str(rate),shift=str(shift),bounds=bounds,
                t_16=times,k=ks,q_1e4=qs,rank_1e15={str(p):rows for p,rows in ranks.items()})


if __name__=='__main__':
    print(json.dumps(report(),separators=(',',':')))
