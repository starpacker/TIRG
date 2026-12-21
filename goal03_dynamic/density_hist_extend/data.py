"""Assemble the signed target on 6051 negative and 293318 positive rows."""
from incoming import *
from math import isqrt,prod,factorial
from collections import Counter
from fractions import Fraction as F
sys.path.insert(0,str(home.parent/'density_hist_band'))
import cone as base
P=1<<40
D=10**12
Y=10**17
FG=10**16
k=F('.357');d=base.d
eta=F('.632310375')
alpha=(1-eta-k)/k
def fetch(work,name,typ):
    a=np.memmap(work/(name+'.bin'),mode='r',dtype=typ)
    assert sha256(a).hexdigest()=={
        'affine':'5e8cf7ac80082417e678fb55ae3734923f7cbd1ce52fb5821b364a52a3113075',
        'basis':'241b811c1c020874c3d1ffbbdac454882db019342a973f8862b5938217aafa41',
        'edges':'c21e98da54bbb74ea90eb3ffdfd02109c64ce74349b61536022fabd760fa32d7'}[name]
    return a
def setting(work):
    neg=[(-p,z//1000,2)for h,p,z,_ in read('density_hist_band/rows')if len(h)<=24]
    pos=fetch(work,'affine','<i8').reshape(-1,3)
    assert len(neg)==6051 and pos.shape==(293318,3)
    return np.vstack([np.array(neg,dtype='i8'),pos])
def edges(work):return fetch(work,'edges','i4,i4,i8')
def whiten(x,e,w,den):
    a=isqrt(x*x*w*FG**2//(48*den**2))
    b=2+isqrt(e*e*w*FG**2//(48*den**2))
    return (a if x>=0 else -a,b)
def target(work,c,dr):
    i='AB'.index(c);j=('plus','minus').index(dr)
    center,source,high=base.budget(c,dr)
    low=[(x*FG//1,2+(e*FG//1))for x,e in source]
    mid=fetch(work,'basis','i8').reshape(4,-1,2)[2*i+j]
    above=json.loads(gzip.decompress((work/(c+'.json.gz')).read_bytes()))
    if c!='A':
        a=json.loads(gzip.decompress((work/'A.json.gz').read_bytes()))
        assert all(h[:2]==g[:2] for h,g in zip(above,a,strict=True))
        del a
    new=[]
    totals=Counter()
    seven=read('density_hist_seven/'+c)[dr]
    counts=Counter()
    for h,o,*v in above:
        n=len(h)//2
        h=bytes.fromhex(h)
        w=(48//o)*prod(factorial(i0)for i0 in Counter(h).values())
        x,e,t=v[3*j:3*j+3]
        assert e>=0 and t>=0 and 48%o==0
        if n==7:counts[n]+=w*(abs(x)+e)**2
        else:counts[n]+=w*t*t
        new.append(whiten(4*x,4*e,w,10**18))
    assert counts[7]==sum(seven['nums'][7:11])
    gram=read('density_hist_blocks/checked')[c][dr]
    rem7=high[7]-F(counts[7],3*10**36)
    other=F(gram['high_total'])-F(sum(counts[n]for n in range(8,13)),3*10**36)
    assert rem7>=0 and other>=0
    f=np.vstack([np.array(low,dtype='i8'),mid,np.array(new,dtype='i8')])
    assert f.shape==(299369,2)and np.min(f[:,1])>=0
    return center,rem7,other,f
def records():
    for c in 'AB':
        for dr in ('plus','minus'):yield c,dr
if __name__=='__main__':
    work=Path(sys.argv[1])
    a=setting(work)
    w=edges(work)
    print(a.shape,len(w))
    for c,dr in records():
        x,y,z,f=target(work,c,dr)
        print(c,dr,float(x),float(y),float(z),np.linalg.norm(f[:,0]/FG))
