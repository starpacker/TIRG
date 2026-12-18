"""Variable symmetric expansion speed and high-radius continuation."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
import numpy as np
from pathlib import Path
from mpmath import iv
import sys
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root/'perimeter'))
import pool
from pool import local
from perimeter.local import sf,T
assert Path(local.__file__).resolve()==root/'perimeter/local.py'
S=8192
P=10**11
W=60000000
R=1024
M=12*S
def lift(q,t):
    # Lower endpoint of z(t) starting at q in the positive half-line.
    K=128
    A=10**12
    a=int(q*A)
    assert 0<=a<=8*A and F(t)*A%K==0
    h=int(F(t)*A/K)
    for _ in range(K):
        x=a+(102*h+99)//100
        a+=h+15*h*A*A//(760*A*A+44*x*x)
    return F(a,A)
def curve(top,bulk,detail=False):
    old=local.updated(top,bulk)
    new=[]
    mat=local.receipt()
    for k,row in zip(local.ranks,mat):
        q=local.hit(k)
        for j,u in enumerate(row):
            z=F(int(u),10**8)
            p=T.qfun(lift(q,F(j,8)))[1]
            new.append((z,p))
            if detail and j:
                for l in (1,2,3):
                    r=F(4*j+l,32)
                    new.append((z*F(4*j+l,4*j)**3,T.qfun(lift(q,r))[1]))
        # Extend the same degree-three polynomial with nonnegative coefficients.
        for j in range(37,64):
            x=F(int(row[-1]),10**8)*F(j,36)**3
            new.append((x,T.qfun(lift(q,F(j,8)))[1]))
    return T.monotone(old+new)
@lru_cache(None)
def distance():
    i=np.arange(M+1,dtype=np.int64)
    k=np.int64(10**6)
    assert 15*int(k)*S*S<2**62
    add=15*k*S*S//(760*S*S+44*i*i)
    return np.cumsum(add)
@lru_cache(None)
def lower():
    import tails
    assert Path(tails.__file__).resolve()==here/'tails.py' and tails.H==S
    flo,cei=tails.grid()
    out=np.asarray([x*P//tails.P for x in flo[:M+1]],dtype=np.int64)
    assert (np.diff(out)<=0).all() and out[0]<P//2
    for i in range(0,M+1,S//8):
        l,u=T.qfun(F(i,S))
        assert F(int(out[i]),P)<=l and F(cei[i],tails.P)>=u
    return out
@lru_cache(None)
def weights(k,supp):
    # b=k/8. Use the exact predeclared supplementary evaluation count.
    assert k>=1
    b=k/8
    n=sf.supplement.copies(b) if supp else 0
    iv.dps=55
    if n:
        assert n-2<4*iv.exp(iv.mpf(k*k)/64)<n-1
    prev=iv.mpf(1)
    values=[]
    for i in range(1,R+1):
        t=iv.exp(-iv.mpf((k*i)**2)/(8*R)**2)
        y=t*(1-(1-t)**(n-1)*(1+(n-1)*t)) if n else t
        v=int(((prev-y)*W).a)
        assert 0<=v<=(prev-y)*W
        values.append(v)
        prev=y
    values.append(int((prev*W).a))
    assert min(values)>=0 and sum(values)<=W
    return np.asarray(values,dtype=np.int64)
def uniform(t,bs,supp):
    lift=distance();tail=lower()
    assert S%(8*R)==0
    D0=int(S*t)
    assert D0/S==t and D0%R==0
    w=np.stack([weights(int(b*8),supp) for b in bs])
    assert np.all((bs*8).astype(int)==bs*8)
    assert P*W<2**63
    d=np.arange(R+1,dtype=np.int64)*int(D0//R)
    limits=np.asarray([ceil(F(T.binomial(int(k),18 if supp else 17))*P*W) for k in sf.ranks],np.int64)
    n=len(bs)
    def good(x):
        end=np.maximum(0,x[:,None]-d[None,:])
        rem=lift[x,None]-lift[end]
        y=np.maximum(0,end-rem//10**6)
        v=tail[y].reshape(len(sf.ranks),n,R+1)
        return ((v*w[None,:,:]).sum(2,dtype=np.int64)>limits[:,None]).ravel()
    hi=np.full(len(sf.ranks)*n,M,np.int64)
    lo=np.zeros_like(hi)
    while (hi-lo).max()>1:
        u=(hi+lo)//2
        test=good(u)
        lo=np.where(test,u,lo)
        hi=np.where(test,hi,u)
    assert good(lo).all()
    return lo.reshape(len(sf.ranks),n)
def grid(supp):
    table=np.zeros((len(sf.ranks),len(sf.grids)),np.int64)
    for t in sorted(set(sf.grids[:,0])):
        sel=sf.grids[:,0]==t
        table[:,sel]=uniform(float(t),sf.grids[sel,1],supp)
    return table
def prices(dense=False,cuts=False):
    assert __debug__
    from heat_profile import certify
    certify()
    with np.load(root/'weakdual/upper.npz') as z:top=z['top']
    mc=curve(top,True,dense)
    if dense:
        import tails
        assert Path(tails.__file__).resolve()==here/'tails.py'
        tr=tails.price(mc)
    else:tr=T.transport(mc)
    print('curve length',len(mc),flush=True)
    rows=[[],[]]
    for supp in (False,True):
        with np.load(root/'weakdual'/('supplement.npz' if supp else 'upper.npz')) as d:
            assert len(set(d['sha']))==len(d['sha'])==256
            data=d['top']
            assert np.all(data<=top) and np.array_equal(data[:,-49:],top[:,-49:])
        raw=sf.layers(mc,supp)
        old=sf.layers(None,supp)
        refined=grid(supp)
        if cuts:
            import conditional
            assert Path(conditional.__file__).resolve()==here/'conditional.py'
            paired=conditional.improve(sys.modules[__name__],mc,raw,supp)
            print('coordinate-dependent shift distances',supp,np.percentile(paired/S-raw/1000,[0,25,50,75,100]),flush=True)
        print('supp, pure distance improvement',supp,np.percentile(refined/S-old/1000,[0,25,50,75,100]),flush=True)
        for j in range(2):
            base=T.points(data,tr,supp,j,[raw,old])
            for i,(v,p,key) in enumerate(base):
                _,kind,t,b,k=key
                if kind or cuts:
                    ix=np.where((sf.grids[:,0]==t)&(sf.grids[:,1]==b))[0]
                    rk=np.where(sf.ranks==k)[0]
                    assert len(ix)==len(rk)==1
                    z=F(int((refined if kind else paired)[rk[0],ix[0]]),S)
                    vtest=T.qfun(z)[1]
                    p=min(p,tr(vtest) if kind else vtest)
                rows[j].append((v,p,key))
    out=[]
    for j,tab in enumerate(rows):
        best=(F(100),)
        total=last=F(0)
        by=[F(0),F(0)]
        prev=F(1)
        group=0
        for v,p,k in sorted(tab):
            total+=(v-last)*prev
            by[group]+=(v-last)*prev
            last=v
            if p<prev:
                group=k[1]
                prev=p
                far=T.far(p)
                val=(total+far,k,float(v),float(p),float(total),float(far),float(by[0]),float(by[1]))
                if val<best:
                    best=val
                    active_far=far
                    active_area=total
                    active_p=p
        print('sector, total, active, area, far, two components',j,float(best[0]),*best[1:],flush=True)
        if dense and cuts:
            assert 0<active_far<F('5.083e-10')<best[0]
            assert best[0]-active_far>0
            assert active_p<F('2.62137e-18')
            upper=iv.mpf('55.04')**2*(iv.mpf('3.53')*iv.mpf('2.62137e-18'))**(iv.mpf(3)/4)+iv.mpf('2.24e-21')
            assert upper<iv.mpf('5.083e-10')
            assert active_area+F('5.083e-10')<(F('9.397e-9'),F('5.057e-9'))[j]
            print('active far below 5.083e-10, sector and amount',j,float(active_far),upper.b)
        out.append(best[0])
    return out
if __name__=='__main__':prices('--dense' in sys.argv,'--cuts' in sys.argv)
