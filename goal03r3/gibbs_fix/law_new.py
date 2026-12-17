"""Static stop-loss bounds for the corrected passive Gibbs field."""
from pathlib import Path
from fractions import Fraction as F
import csv,sys
here=Path(__file__).resolve().parent
base=here.parents[1]
sys.path[:0]=[str(here),str(here.parent/'clock')]
import honest
from normal import seed,step,iv,R,rr
mu=F('.113344')
variance=4096*F('2.413e-7')
a,b,B=map(F,('.160','.31','.235'))
def verify():
    assert honest.angular()
    small,large=map(honest.raw,(128,512))
    assert (small['sha']==large['sha'][:128]).all()
    for name in ('T','D','W'):
        assert (small[name]<=large[name]).all()
    return True
def mean(m):
    z=honest.raw(m)
    d=F(134 if m==128 else 67,10**6)
    assert d*d*z['n']>34*(variance+d*mu/3)
    return z['mean']+d
def probability(i):
    return min(honest.bound(int(d['D'][i-1200]),d['n']) for d in map(honest.raw,(128,512)))
def law():
    assert verify()
    with (base/'research338/excess.csv').open() as f:
        levels={F(64*int(k),100000):F(int(e),10**36) for k,e in csv.reader(f)}
    assert min(levels)==F('.256') and max(levels)==F('3.008')
    s=min(v for x,v in levels.items() if x<=F('.34'))
    for k in range(3399,1599,-1):
        s+=probability(k)/10000
        x=F(k,10000)
        if k%5==0:levels[x]=min(levels.get(x,1),s)
    hull=[]
    for x,y in sorted(levels.items()):
        while len(hull)>1:
            (u,q),(v,r)=hull[-2:]
            if (r-q)*(x-v)<(y-r)*(v-u):break
            hull.pop()
        hull.append((x,y))
    out=[]
    for (x,y),(u,q) in zip(hull,hull[1:]):
        slope=(y-q)/(u-x)
        assert 0<slope<1
        pts=[x]+[v for v in sorted({a,b,B}) if x<v<u]+[u]
        for lo,hi in zip(pts,pts[1:]):
            out.append((lo,hi,y-slope*(lo-x),y-slope*(hi-x),seed(slope)))
    assert all(v[-1]<=w[-1] for v,w in zip(out,out[1:]))
    assert all(R(v[-1])/step>=iv.sqrt(2*rr(B)) for v in out if v[0]>=b)
    assert out[0][0]==a and out[-1][1]==F('3.008')
    return out
grid=law()
if __name__=='__main__':
    for m in (128,512):
        z=honest.raw(m)
        print('N, sample mean+, Bernstein upper, rejection gap',z['n'],float(z['mean']),float(mean(m)),z['gap'])
    print('segments',len(grid))
    for x,y,r,s,i in grid:
        if (x*40).denominator==1 or x in (a,b,B):print('knot',float(x),float(r),i)
    print('end',float(y),float(s))
