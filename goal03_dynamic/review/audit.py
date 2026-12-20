"""Verify the published W_p budgets using only the archived auxiliary fields and ten/radii.json.

No imports of the producer.  The only nonexact arithmetic used for certification is
binary64 +,-,*,/ rounded out one ULP by nextafter. The square root and argmin are
untrusted proposals.  Keep the upstream 1e-6 column guarantee and iid hypothesis.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, factorial
from itertools import product
from pathlib import Path
import json, os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np

assert __debug__
here=Path(__file__).resolve().parent
n=163840
orders=(6,8,10,12,14)
prices=2
lam=F(3,25)
mass=F(1487,500)
eps=F(1,10**6)
slope=F('0.04058')
ks=(0,3,8,20,64,800,4000,30000,80000)
qs=(3689,3570,3490,3368,3165,2480,1910,865,0)
dlo,dhi=F('2.50662827'),F('2.50662828')


def constants():
    # Nonzero convolution bound, enumerated directly using integer wave vectors.
    def wave(k):
        return 9*sum(a*a for a in k)
    ball={i:wave(i) for i in product(range(-3,4),repeat=3) if 0<wave(i)<=81}
    sums={l:F(0) for l in ball}
    for i,j in product(ball,repeat=2):
        l=tuple(a+b for a,b in zip(i,j))
        if l in ball:
            m=tuple(a-b for a,b in zip(i,j))
            w=1 if m in ball else 2
            sums[l]+=F(ball[l],w*ball[i]*ball[j])
    assert len(ball)==122 and max(sums.values())<F('1.529')**2
    assert slope==(F('1.529')+F(1,2))/50
    # Closed reduction of kappa_b by cancelling the v_b terms.
    def kappa(b):
        return F(3,5000)/(1-24*b)
    delta=81*(kappa(F('.03'))-kappa(F('.005')))
    alpha=27*(8*slope)**4/(256*F('.479')**3)
    assert delta<F('.119') and alpha<F('.011') and mass+81<84
    assert (mass+81)/4<21 and mass*slope>F('.04')
    def atan(x,r):
        return sum(F((-1)**i,(2*i+1)*x**(2*i+1)) for i in range(r))
    assert dlo**2<32*atan(5,14)-8*atan(239,5)
    assert dhi**2>32*atan(5,15)-8*atan(239,4)
    return dict(convolution_square=str(max(sums.values())),kappa_change=str(delta),far_max=str(alpha))


def normal_lower(x):
    # Mills' continued fraction with last denominator x and 127 interior levels.
    if x==0:
        return F(1,2)
    v=F(0)
    for j in range(127,0,-1):
        v=F(j)/(x+v)
    h=x*x/2
    a=sum((-h)**j/factorial(j) for j in range(56))
    return a/(dhi*(x+v))


def risk():
    out=[]
    for k,q in zip(ks,qs):
        mu=F((n*normal_lower(F(q,1000))*10**6)//1,10**6)
        assert mu>k
        rate=mu
        if k:
            # Poisson-form optimal Chernoff, with an upper bound on log(mu/k).
            z=(mu-k)/(mu+k)
            upper=2*sum(z**j/j for j in range(1,80,2))+2*z**81/(81*(1-z*z))
            rate-=k*(1+upper)
        assert rate>18
        out.append([k,int(rate*10000)])
    trials=len(ks)*66*len(orders)*prices
    exp18=sum(F(18**j,factorial(j)) for j in range(100))
    assert trials/exp18<F(91,10**6)
    return dict(cases=trials,rank_and_chernoff_exponent_floor_1e4=out)


def density_upper(x):
    # exp(-h) <= (1 + h/M)^(-M), with downward integer rounding of denominator.
    s=10**50
    v=s+int(s*x*x/2**41)
    for _ in range(40):
        v=(v*v)//s
    return F(s,v)/dlo


def survival(x):
    if not x:
        return F(1,2)
    r=min(F(1,2),density_upper(x)/x)
    return F(ceil(r*10**45),10**45)


def integral(p,rows,w):
    # Flip axes in the finite staircase: integrate the least threshold over risk.
    b=rows[65][0]
    assert all(b>=x>0 for row in rows[:65] for x in row)
    pairs=[(survival(F(q+125*j,1000)),z) for j,row in enumerate(rows[:65]) for q,z in zip(qs,row)]
    level=b
    previous=F(0)
    total=F(0)
    for r,z in sorted(pairs+[(F(1),b)]):
        total+=level*(r-previous)
        level=min(level,z)
        previous=r
    a=2*p+4
    L=8+F(qs[0],1000)
    tail=b*a*density_upper(L)/(L*(8*L-a+1))
    assert total+tail<w**p
    return {'Wp':str(w),'integral_ceil_1e13':ceil(total*10**13),
            'tail_ceil_1e25':ceil(tail*10**25),'relative_slack_floor_ppm':int((w**p/(total+tail)-1)*10**6)}


def up(x):
    return np.nextafter(x,np.inf)


def down(x):
    return np.nextafter(x,-np.inf)


def ub(x):
    y=up(float(x))
    assert F(float(y))>=x
    return y


def lb(x):
    y=down(float(x))
    assert F(float(y))<=x
    return y


def cap(p,b,A,H):
    # z is only a proposal. The sign check below proves z exceeds the unique
    # positive root for the rounded-out objective, even if A is negative.
    a=p*A
    r=np.sqrt(a*a+4*(p*p-4)*float(b)*H)
    z=(r-a)/(2*(p+2)*float(b))*(1+1e-9)
    assert np.min(z)>0 and np.min(H)>0 and np.isfinite(z).all()
    g=down(down(lb((p+2)*b)*z)+down(p*A))
    assert (down(g*z)>=up((p-2)*H)).all()
    value=up(ub(F(2,p)/lam)*up(H+up(up(ub(b)*z)*z)))
    for _ in range(p//2-1):
        value=up(value*z)
    return value


def node(X,Y,j):
    t=F(min(j,64),8)
    def horner(cols):
        y=Y[cols[-1]]
        for i in reversed(cols[:-1]):
            y=up(Y[i]+up(float(t)*y)) if t else Y[i]
        return y
    R2=up(horner(range(7,13))*horner(range(7,13)))
    hs=horner((13,14,15))
    op=horner((6,14,15))
    b=F('.03') if j else F('.005')
    if not j:
        f=down(X[16]-ub(eps))
        u=F(0)
    else:
        f=down(X[18]-ub(eps+F('.119')+slope*t))
        u=F('.119')*mass-1+(slope*mass-F('.04'))*t
    assert f.min()>.15
    choices=[]
    if j==65:
        choices.append((lb(-2-F('.011')*84-lam),up(21*R2)))
    else:
        for m in (8,17,26,35):
            frac=F(m,40)
            A=down(down(lb((1-frac)*mass)*f)+lb(u-lam))
            offset=up(R2/down(lb(4*frac)*f))
            choices.append((A,offset))
    for p in orders:
        C=up(up(hs*hs)+up((p-2)*up(op*op)))
        result=np.inf
        for A,offset in choices:
            result=np.minimum(result,cap(p,b,A,up(C+offset)))
        assert np.min(result)>0 and np.isfinite(result).all()
        yield p,np.sort(result)


def audit():
    result={'constants':constants(),'risk':risk()}
    src=here.parents[1]/'goal03r21'/'static.npy'
    assert sha256(src.read_bytes()).hexdigest()=='73b9b76ecb342657418d1a127586a0ad92937d76473718a4a3f1c1f9cfb6ecbf'
    data=json.loads((here.parent/'ten'/'radii.json').read_text(encoding='utf8'),parse_float=F)
    assert list(ks)==data['k'] and list(qs)==data['q_milli']
    X=np.ascontiguousarray(np.load(src,allow_pickle=False).T)
    assert X.shape==(19,n) and X.dtype==np.float64 and np.min(X[6:16])>0
    assert down(np.min(X[18])-ub(eps+F('.119')))>ub(F('.479'))
    Y=up(X+ub(eps))
    result['integrals']={p:integral(p,data['ranked'][str(p)],data['W'][str(p)]) for p in orders}
    checked=0
    for j in range(66):
        for p,ordered in node(X,Y,j):
            for k,limit in zip(ks,data['ranked'][str(p)][j],strict=True):
                assert F(float(ordered[-1-k]))<=limit,(p,j,k,ordered[-1-k],float(limit))
                checked+=1
    result.update(ranks_verified=checked,auxiliary_columns='iid Gaussian and upstream absolute errors <=1e-6 assumed')
    return result


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
