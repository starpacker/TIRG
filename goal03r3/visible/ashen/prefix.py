"""Finite-family replay of historical 283 costs, only k=27 needed.
No fresh quadrature points. Integer dyadic aggregation and log lower sums.
"""
from pathlib import Path
import json,sys,os
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[var]='1'
import numpy as np
from mpmath import iv
base=Path(__file__).resolve().parents[2]
repo=base.parent
sys.path.insert(0,str(base/'clock'))
import normal
sys.path.insert(0,str(repo/'research162'))
import cover
iv.dps=45
R=iv.mpf
def choose():
    q=normal.cdf(39300000)
    risk=192*iv.exp(-R('13.75'))+576*iv.exp(-393216*q)
    assert risk<R('.0003')
    a=R(0)
    avg=R(0)
    for j in range(43):
        a=R('.00228')+R('.99732')*a
        if j>=27:avg+=a/R('.146')/16
    assert avg<R('.481')*R('1.105')
    z=R('.213')+R('.787')*avg
    L=R('1.37')
    for r,w in [(R(31)/32,z**(R(31)/32)),(R(4)/5,2*iv.exp(R('.001')*R('15.168')**2)*(z*R('.2399'))**R('.8'))]:
        ratio=L*w*(1+(2*L)**(-r))/(8*R('.692'))
        print('minimum unsaturated cap',float(ratio.b))
        assert ratio<R('.22')
    # Local G_{L,T} <= 1.37 (1-exp(-2s)).
    from direction import prices,cosh
    m=R('1.2')
    assert L*(1-iv.exp(-2*m))>m
    for _,ell,t,_,_ in prices():
        la=1/(iv.exp(ell)-1)
        v=iv.sqrt(1+2*la+(la*cosh(t))**2)-la*cosh(t)
        assert iv.log(1+v/la)>L*iv.exp(-m)
    # Larger envelope for the simultaneous saturation events.
    assert R('1.47')*(1-iv.exp(-2*L))>L
    print('joint risk, 16-index tilt',risk.b,avg.b)
    return risk.b
def radius():
    # A deterministic screen. For each bound use only *strict* separation,
    # with the same 5e-5 engineering guard as the preceding coverage checks.
    from scipy.special import ndtr,ndtri
    X=cover.data()
    assert X.shape==(12,393216)
    assert X[4].max()<=15 and X[1].max()**4<=525 and X[7].max()<=125 and X[10].max()<=650
    limits=(15,18,21,25,30,40,50,65,85,110,150,200,274)
    candidates=(0,10,20,30,35,40,45,50,55,60,65,70,80,90,100,115,130,150,170,200,230,260,300)
    maximum={}
    for v in candidates:
        M,t,_=cover.compute(X,v/100)
        M=M*1.105
        assert np.min(M)>0
        def D(u):return ndtr(ndtri(np.minimum(1.,u))+t)
        val=2*1.47*(D(M)+D(M/(2*1.47)))
        maximum[v]=float(val.max())
        print('radius and peak',v,maximum[v],flush=True)
    cost=R(0)
    for u,v in zip(limits,limits[1:]):
        i=max([j for j,b in maximum.items() if b+.00005<u/100],default=-1)
        assert i>=0
        w=normal.cdf((393+i)*100000)
        print('saturation level, radius, upper',u,i,w.b)
        cost+=(v-u)*w/100
    cost+=R('2.74')*R('4e-9')
    print('fee per step',cost.b)
    return cost.b
def fixed(x):
    # Input upper costs and p are binary64, nonnegative and dyadic.
    n,d=float(x).as_integer_ratio()
    assert n>=0 and d<=1<<128
    return n<< (129-d.bit_length())
def matrix_sum(v):
    assert v.shape[1]==64 and np.all(np.isfinite(v)) and np.all(v>=0)
    nodes=np.maximum.accumulate(v,axis=1)[:,27:43]
    return [sum(map(fixed,row)) for row in nodes]
def loglo(u,v):
    """floor of 1e13 times lower atanh bound to log(u/v)."""
    assert u>0 and v>0
    p=u-v
    q=u+v
    d=3*(q*q-p*p)
    return ((2*p*d-2*abs(p)**3)*10**13)//(q*d)
def price():
    cols=(22,24,26,28)
    table={c:[0,0] for c in cols}
    nh=ns=0
    for j in range(96):
        def load(k):
            return np.load(repo/f'research{k:03}'/(('block' if k==53 else 'extra')+f'{j:03}.npz'))
        with load(53) as a:
            rng=np.random.default_rng(0)
            rng.bit_generator.state=json.loads(a['before'].item())[2]
            p=a['probs']
        assert len(p)==4096 and p.min()>0 and p.max()<.125
        r=rng.random(len(p))
        mask=r<8*p
        mask0=r<p
        ns+=int(mask.sum())
        nh+=int(mask0.sum())
        base_price={}
        for k in (53,161,176):
            with load(k) as data:
                rows=data['select'] if k==53 else data['rows']
                base_price.update(dict(zip(rows,matrix_sum(data['vals']))))
        assert sorted(base_price)==np.flatnonzero(mask).tolist()
        other={}
        for k in (199,204,283):
            with load(k) as data:
                rows=data['rows']
                assert np.array_equal(rows,np.flatnonzero(mask if k==199 else mask0))
                other[k]=dict(zip(rows,matrix_sum(data['vals'])))
        for i,a in base_price.items():
            b=min(a,other[199][i])
            hit=mask0[i]
            d=min(b,other[204][i],other[283][i]) if hit else b
            f=fixed(p[i])
            for c in cols:
                denom=128*c*f
                lower=min(denom,100*d)
                for l,m in enumerate((a,b)):
                    upper=min(denom,100*m)
                    num=denom-upper+(8*(upper-lower) if hit else 0)
                    table[c][l]+=loglo(num,denom)
    assert nh==10420 and ns==83397
    print('number of hits',ns,nh)
    best=R('1')
    for c,(a,b) in table.items():
        product=(iv.exp(R(a)/10**13)+iv.exp(R(b)/10**13))/2
        prior=c*(1-iv.exp((iv.log(product)-R('13.75'))/393216))/100
        print('cap in cents, log lower grid, upper',c,a,b,prior.b,flush=True)
        best=min(best,prior.b)
    return best
if __name__=='__main__':
    choose()
    if 'cost' in sys.argv:price()
    elif 'radius' in sys.argv:radius()
    else:
        a=price()
        b=radius()
        c=16*(R('.692')*a+b)
        print('trigger upgrade',c.b)
        print('new dynamic constant',(R('.000429479')-R('.00029918933')+c).b)
