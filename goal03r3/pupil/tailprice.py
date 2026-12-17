"""One-row upper tails in micro units. Does not need main.npz for probabilities."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
import sys
import numpy as np
from scipy.special import betaincinv
from mpmath import iv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'adjoint'))
import tube
iv.dps=50
R=iv.mpf
ranks=(1,2,4,8,16,32,64,128)
caps=(80000,240000,40000,120000,12000,36000)
def order(N,r):
    # Beta inversion only proposes a point. The binomial CDF below certifies it.
    v=betaincinv(r,N-r+1,1-np.exp(-18.))
    m=10**13
    p=F(ceil(v*m)+2,m)
    y=tube.rr(p)
    term=(1-y)**N
    prob=term
    for i in range(1,r):
        term*=y*(N+1-i)/((1-y)*i)
        prob+=term
    assert prob<iv.exp(-18)
    return p
def success(a):
    v=1-(1-iv.exp(-tube.rr(a)**2))**64
    low=F(float(np.nextafter(float(v.a),0)))
    assert 0<tube.rr(low)<=v
    return low
def probs(last,t,scale,recheck=False):
    assert last in (256,512) and len(t)==272 and t[0]==scale[0]==0
    p=np.array([order(last*16384,r) for r in ranks],dtype=object)
    a=np.array([F(v)/F(s) for v,s in zip(t[1:],scale[1:])],dtype=object)
    assert min(a)>0
    if recheck:
        import recheck as rc
        pp=rc.grid(p[:,None],t[1:],a)
    else:pp=tube.grid(p[:,None],t[1:],a)
    return np.column_stack((np.nextafter(p.astype(float),np.inf),pp))
def checked(last):
    with np.load(here/f'tails_{last}.npz') as d:
        top=d['top']
        idx=d['idx']
        assert len(set(d['sha']))==len(d['sha'])==last
        assert all(len(str(s))==64 for s in d['sha'])
        assert np.array_equal(d['ranks'],ranks)
        assert top.shape==idx.shape==(128,3,272)
        assert np.isfinite(top).all() and top.min()>0 and np.diff(top,axis=0).min()>=0
        assert idx.min()>=0 and idx.max()<last*16384 and np.diff(np.sort(idx,axis=0),axis=0).min()>0
        return top,idx,d['t'],d['scale']
def schedule(top,pp,j):
    assert pp.shape==(8,272)
    assert np.isfinite(pp).all() and pp.min()>0 and pp.max()<=1
    v=top[-np.array(ranks),j,:]
    assert v.shape==pp.shape
    return [(F(v[a,b]),F(pp[a,b]),(int(ranks[a]),int(b))) for a,b in np.ndindex(v.shape)]
def integrate(rows,j,c):
    # Dynamic survival integral. Choose the last rank after adding the remote fee.
    power=2 if j<2 else 1
    far=F(5*10**15)/F('1.273')
    if j==2:far=F('1.2729e15')/F('1.313')
    x=total=F(0)
    mass=F(1)
    eps=F('1.301e-34')
    best=far*(1+eps)
    path=[]
    k=0
    for v,p,meta in sorted(rows):
        if p>=mass:continue
        z=max(F(0),v**power-c)
        assert z>=x
        contribution=(z-x)*mass
        total+=contribution
        mass=p
        x=z
        path.append((meta,v,p,contribution))
        if total+far*(mass+eps)<best:
            k=len(path)
            best=total+far*(mass+eps)
    return best,path[:k]
def calculate(results,verbose=False,main=None):
    if main is None:
        import centers
        assert np.array_equal(centers.caps,caps)
        main=centers.bounds(verbose)
    opt=[]
    for j in range(3):
        rows=[(v,p,(tag,*pos)) for tag,top,pp in results for v,p,pos in schedule(top,pp,j)]
        allcost=[]
        for i in range(2*j,2*j+2):
            tail,path=integrate(rows,j,caps[i])
            allcost.append(main[i]+tail)
            if verbose:
                print('column cap clipped tail total',j,caps[i],*map(float,[main[i],tail,allcost[-1]]))
                if path:
                    m=max(path,key=lambda z:z[-1])
                    print('worst stripe',m[0],*map(float,m[1:]),'last mass',float(path[-1][2]))
        opt.append(min(allcost))
    if verbose:print('combined upper micro2 micro2 micro',list(map(float,opt)))
    return opt
def collect(levels,second=False):
    rows=[]
    for last in levels:
        top,idx,t,s=checked(last)
        rows.append((str(last),top,probs(last,t,s)))
        if second:
            import retest
            new=retest.ceiling(last,top,idx)
            rows.append((str(last)+'x64',new,probs(last,t,s,True)))
    return rows
if __name__=='__main__':
    if 'test' in sys.argv:
        import tiles
        for last in (256,512):
            m=probs(last,tiles.t,tiles.scale)
            print(last,m.min(),m.max(),[float(order(last*16384,r)) for r in ranks],flush=True)
    else:
        levels=[int(x) for x in sys.argv[1:] if x.isdigit()]
        calculate(collect(levels or [256,512],'x64' in sys.argv),True)
