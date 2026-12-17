"""B source-only rebuild from 128 integer blocks and two independent order-statistic grids.
Never import the old 053, calendar or projection modules.
"""
import sys,os
from pathlib import Path
from fractions import Fraction as F
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
from mpmath import iv
base=Path(__file__).resolve().parents[1]
for path in ('bridge','lag'):sys.path.insert(0,str(base/path))
import numpy as np
import series as s,leg_price as lp,prices
import price as pt
iv.dps=54
R=iv.mpf
sq=iv.sqrt
def rr(x):
    x=F(x)
    return R(x.numerator)/x.denominator
def static():
    assert (pt.base.resolve(),lp.base.resolve())==(base/'bridge_tail',base/'bridge')
    assert np.array_equal(s.b.q,s.b.force.K+2)
    assert np.array_equal(lp.r.m.Q,s.b.q)
    assert np.array_equal(pt.N,2**22)
    with np.load(base/'bridge_tail/upper.npz') as pack:
        assert len(set(pack['sha']))==64
        top=pack['top']
        assert np.all(np.isfinite(top)) and (np.diff(top,axis=0)<=0).all()
        tails=pt.price(top)
    with np.load(base/'bridge/leg.npz') as pack:
        assert len(set(pack['sha']))==64
        top=pack['top']
        assert np.all(np.isfinite(top)) and (np.diff(top,axis=0)<=0).all()
        limb=lp.table(top)
    N=2**23
    assert s.N==N
    sums=np.zeros((8,29),object)
    for i in range(128):
        with np.load(base/'bridge/parts'/f'block{i:03d}.npz') as fire:
            assert int(fire['part'])==i and fire['min_abs_ell']>1e-10
            sums+=fire['logs'].astype(object)
    def raw(i):
        idx=list(range(8)) if i>2 else [0]
        fee=([tails[1],tails[0],tails[0]][i] if i<3 else None)
        def one(j):
            # The clipped-statistic buffer includes the logarithmic accumulation.
            price=F(int(s.cost[i]))-F(sums[j,i],2**32)
            lam=([F(3),F(160),F(160)][i] if i<3 else F(7,8)/F(float(s.caps[j,i])))
            return (price/(lam*N)+F('2e-9')+(fee if i<3 else F(float(limb[j,i-3]))))/F('1.273945')
        x=min(one(j) for j in idx)
        assert x>0
        return rr(x)
    upper=['.002315679','.002307456',
           '.313569','.280129','.205248','.224360','.213677','.174759',
           '.474314','.455066','.435090','.442078','.437598','.431617',
           '.069011','.084499','.119186','.060006','.072495','.094867',
           '.549428','.549526','.550011','.549408','.549471','.549678',
           '.021594','.103204']
    y=[raw(i)**(R(1)/int(p)) for i,p in enumerate([2,2,*s.powers],1)]
    for i,(u,m) in enumerate(zip(y,upper),1):
        print(i,float(u.b),m,flush=True)
        assert u<R(m)
    return y[2:]

def check_bridge(y):
    dp,dz,d4p,d4z,gp,gz,g4p,g4z=[y[j:j+3] for j in range(0,24,3)]
    A2,A4=y[-2:]
    a=[1-F('.000975')*(q+F('1.67')) for q in (10,19,46)]
    b=[a[j-1]*a[(j+1)%3] for j in range(3)]
    t=[x**4-z**4 for x,z in zip(a,b)]
    c=[F('-.115'),(F('.92')*t[2]+F('.115')*t[0])/t[1],F('-.92')]
    assert sum(u*v for u,v in zip(t,c))==0 and all(v<0 for v in c)
    move=reject=direct=HS2=drift=R(0)
    for j in range(4):
        for r in range(j):
            C=[rr(abs(v)*x**(3-j)*z**r) for v,x,z in zip(c,a,b)]
            E=[rr(abs(v)*z**(3-j)*x**r) for v,x,z in zip(c,a,b)]
            def dot(X,u,v):return sum(t*x*z for t,x,z in zip(X,u,v))
            direct+=(dot(C,gz,dp)+dot(E,dz,gp))/4000
            h2=sq(dot(C,C,[u**2 for u in dp])/12)
            h4=sq(dot(C,C,[u**2 for u in d4p])/12)
            weight=R(3-r)/14
            HS2+=weight*h2**2
            move+=weight*prices.displacement(j-r-1,h2,h4)**2
            drift+=weight*(h4*22604/10**6)**2
            reject+=weight*prices.rejection(j-r-1,R(0),h4)**2
    m=sq((A2+sq(move)+sq(drift))**2/500+(2*HS2+(A4*R('15.82')+sq(reject))**2)/10**6)
    print('deterministic direct, reverse projection RMS',direct.b,m.b)
    assert direct<R('.000069701') and m<R('.002248586')

if __name__=='__main__':
    check_bridge(static())
    assert not set(sys.modules).intersection({'law','calendar_bound','project','replay'})
