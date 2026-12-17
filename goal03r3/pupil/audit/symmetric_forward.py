"""Heat-flow correction to the frozen forward two-sector tail test. No new data."""
import os,sys
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
from mpmath import iv
import numpy as np
base=Path(__file__).resolve().parents[2]/'weakdual'
sys.path.insert(0,str(base))
import transport as T, layers as L, supplement
from layers import R,STEP,W,P,QMAX,grids,ranks
assert STEP==1000 and P*W<2**63 and R==128
def reach(q,t):
    """Starting z=-x, enlarge through t to reach -q."""
    t=F(float(t))
    assert q>0
    M=q+F('1.02')*t
    v=1+F(3,4)/(38+F(11,5)*M*M)
    x=q+t*v
    assert x<=M
    return x
def curve(top,bulk):
    points=T.mbounds() if bulk else []
    vals=top[:,-len(T.ms):]
    for j,k in enumerate(ranks):
        q=T.enlarge(int(k),0.,False)
        for i,t in enumerate(T.ms):
            points.append((F(float(vals[j,i])),T.qfun(reach(q,t))[1]))
    return T.monotone(points)
@lru_cache(None)
def weights(b):
    # Exact supplementary success curve instead of the uniform .908 reduction.
    iv.dps=48
    m=supplement.copies(b)
    y=4*iv.exp(iv.mpf(b)**2)
    assert m-2<y<m-1
    v=[]
    for i in range(R+1):
        r=iv.exp(-(iv.mpf(b)*i/R)**2)
        v.append(r*(1-(1-r)**(m-1)*(1+(m-1)*r)))
    v.append(iv.mpf(0))
    result=[]
    for x,z in zip(v,v[1:]):
        c=int(((x-z)*W).a)
        assert 0<=c and c<=(x-z)*W
        result.append(c)
    assert sum(result)<=W
    return np.array(result,dtype=np.int64)
def group(t,bs,mc=None,supp=False):
    # Use the existing integer layer rule. The old real radii and orientation
    # penalty b stay fixed, only the probability of the real ball changes.
    table=L.normal()
    n=len(bs)
    th=int(STEP*t)
    assert F(th,STEP)==F(float(t))
    # M=(4.8+1.02*t) upper bounds every relevant -z. Check after bisection.
    M=4800+ceil(F(51*th,50))
    def lift(dist):
        return dist+(dist*(15*STEP**2))//(760*STEP**2+44*M**2)
    assert lift(th)<=M
    k=np.arange(R+1,dtype=np.int64)
    prob=np.zeros(1,np.int64)
    if mc is not None:
        m,prob=L.scalar_curve(mc)
        score=(th*k[:,None]-(R-k[:,None])*m[None,:])//R
        score=np.where(score>=0,lift(score),-QMAX)
    else:
        score=lift(th*k//R)[:,None]
    gate=np.stack([(weights if supp else L.weights)(float(b)) for b in bs])
    assert np.all(gate.sum(1)<=W) and gate.min()>=0
    limits=np.array([ceil(F(T.binomial(int(r),18 if supp else 17))*P*W) for r in ranks],np.int64)
    def passes(z):
        q=QMAX-z[:,None,None]+score[None,:,:]
        v=table[q.clip(0,2*QMAX)]
        if mc is not None:
            v=np.maximum((v-prob[None,None,:]).max(2),0)
            v[:,-1]=table[(QMAX+lift(th)-z).clip(0,2*QMAX)]
        else:v=v[:,:,0]
        return ((v.reshape(len(ranks),n,R+1)*gate[None,:,:]).sum(2,dtype=np.int64)>limits[:,None]).ravel()
    lo=np.zeros(n*len(ranks),np.int64)
    hi=np.full_like(lo,M+1)
    while (hi-lo).max()>1:
        mid=(lo+hi)//2
        good=passes(mid)
        lo=np.where(good,mid,lo)
        hi=np.where(good,hi,mid)
    assert np.all(passes(lo)) and lo.max()<=M and lo.min()>=0
    return lo.reshape(len(ranks),n)
def layers(mc=None,supp=False):
    out=np.zeros((len(ranks),len(grids)),np.int64)
    for t in sorted(set(grids[:,0])):
        sel=grids[:,0]==t
        out[:,sel]=group(float(t),grids[sel,1],mc,supp)
    return out
def tails(bulk=True,extra=True):
    with np.load(base/'upper.npz') as z:
        top=z['top']
        assert len(set(z['sha']))==len(z['sha'])==256
    assert top.shape==(len(ranks),1001) and np.isfinite(top).all()
    mc=curve(top,bulk)
    tr=T.transport(mc)
    print('bulk scalar, supplement, active scalar points',bulk,extra,len(mc),flush=True)
    columns=[[],[]]
    for supp in ([False,True] if extra else [False]):
        if supp:
            with np.load(base/'supplement.npz') as z:
                new=z['top']
                assert len(set(z['sha']))==len(z['sha'])==256
                assert np.all(new<=top) and np.array_equal(new[:,-49:],top[:,-49:])
        else:new=top
        tested=[layers(mc,supp),layers(None,supp)]
        print('supp, certified distances',supp,*[(x.min(),x.max()) for x in tested],flush=True)
        for j in range(2):
            columns[j]+=T.points(new,tr,supp,j,tested)
    out=[]
    for j,rows in enumerate(columns):
        total=last=F(0)
        best=(F(1000),)
        cur=F(1)
        for v,p,index in sorted(rows):
            total+=(v-last)*cur
            last=v
            if p<cur:
                cur=p
                tail=T.far(p)
                row=(total+tail,index,float(v),float(p),float(total),float(tail))
                if row<best:best=row
        assert len(best)>1
        out.append(best[0])
        print('sector, upper, active rank, cutoff, survival, area, far',j,float(best[0]),*best[1:])
    return out
def joint(extra=True):
    import certificate,center
    main=center.bounds()
    v=tails(True,extra)
    r=[certificate.root_upper(max(F(0),a)+b) for a,b in zip(main,v)]
    print('symmetric T4 odd, even',*map(float,r))
    return r
if __name__=='__main__':
    from heat_profile import certify
    certify()
    if '--joint' in sys.argv:joint('--base' not in sys.argv)
    else:tails('--nobulk' not in sys.argv,'--base' not in sys.argv)
