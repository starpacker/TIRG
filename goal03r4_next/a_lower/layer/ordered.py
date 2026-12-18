"""Ordered-edge pairing with dense multipliers and a physical high-action remainder."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
import sys,os,json
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
here=Path(__file__).resolve().parent
root=here.parents[2]
r3=root/'goal03r3'
sys.path[:0]=[str(root),str(r3/'timeblock')]
from goal03r4_next.a_lower.cone import force
import window,spectral
from spectral import orig,scale,np,hull,rr,iv,R
import thermal as th
from mpmath.libmp import to_rational
assert Path(th.__file__).resolve()==r3/'weakdual/spectrum/thermal.py'
th.clock.probability=force.probability
iv.dps=46
def end(x):return F(*to_rational(x._mpi_[1]))
@lru_cache(None)
def slope(K):
    x=F(K,3200)
    a=F(1);c=s=F(0)
    assert 40<=K<=90
    for i in range(1,18):
        a*=x/i
        if i%2:s+=a
        else:c+=a
    tail=2*a*x/18
    return ceil(scale*(c+tail)),ceil(scale*(s+tail))
def certify(K):
    path=here/f'proposal_{K}.npz'
    B,W=orig.inputs(path)
    pre,post,m=spectral.weights(path)
    old=orig.coefficients
    try:
        orig.coefficients=lambda:slope(K)
        assert slope(90)==old()
        for q in range(2):
            a,b,c=orig.witness(B,W,q,F(1),m[q])
            for i in range(63):
                k=pre[q] if i<48 else post[q]
                a[i,i]+=scale-ceil(scale/k)
            orig.certify(a,b,c,True)
    finally:orig.coefficients=old
    return W,pre,post,m
def cost(W,K):
    # Any positive vector works for this scaled diagonal majorant.
    assert len(W)==2 and W[0].shape==(62,62)
    v=[end(th.layer(i,K)) for i in range(1,63)]
    a=[max(1,ceil(float(x)**.5*1e15)) for x in v]
    def L(i):
        return F(max(sum(abs(int(w[i,j]))*a[j] for j in range(62)) for w in W),a[i]*scale)
    total=sum(x*L(i) for i,x in enumerate(v))
    return total
def data():
    d=json.loads((r3/'thermal.txt').read_text(encoding='utf-8').splitlines()[-1])
    cols={k:F(v) for k,v in d['forms'].items()}
    forms=window.primary(cols)
    line=(here.parent/'quote.txt').read_text(encoding='utf-8').splitlines()[-1]
    assert line.startswith('receipt ')
    b=json.loads(line[8:])['angular']
    return forms,{k:F(v) for k,v in b.items()}
def run(K):
    forms,back=data()
    W,pre,post,m=certify(K)
    fee=(F(497,10**9),F(958,10**9))
    E=forms.charge(fee)
    lower=sum(rr(pre[q])*hull(E,post[q]/pre[q],q) for q in range(2))
    y=sum(back[k]*m[q] for q,k in enumerate(('even2','odd2')))
    tail=cost(W,K)
    x=end(lower)
    cross=F(ceil(end(iv.sqrt(rr((x+tail)*y)))*10**12),10**12)
    assert cross**2>=(x+tail)*y
    print('cut',K,'energy',float(x),'tail',float(tail),'relative',float(tail/x),'back',float(y),'cross',float(cross))
    return dict(K=K,energy=x,tail=tail,back=y,cross=cross)
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    assert __debug__
    args=list(map(int,sys.argv[1:])) or [47,50,53,57]
    with ProcessPoolExecutor(max_workers=4) as pool:
        receipts=list(pool.map(run,args))
    print('receipt '+json.dumps(receipts,default=str))
