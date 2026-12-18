"""Joint deterministic error budget; does not evaluate the remaining camera integral."""
from fractions import Fraction as F
from pathlib import Path
import sys,math
from mpmath import iv
root=Path(__file__).resolve().parents[2]
R=iv.mpf
def rr(x):
    q=F(x)
    return R(q.numerator)/q.denominator
grid=(0,1,2,3,4,6,8,10,12,14,17,20,25,30,36,42,50,60,72,85,100,120,140,160,185,210,240,270,300,330)
levels=(0,190,297,392,480,642,791,929,1058,1180,1353,1515,1766,1998,2257,2499,2801,3151,3539,3929,4348,4864,5344,5793,6319,6814,7372,7900,8400,8877)
def passive():
    sys.path.insert(0,str(root/'research214'))
    from new import radial
    assert getattr(radial,'data')[-1][1]==0
    assert iv.dps==32
    for t,c in zip(grid[1:],levels[1:]):
        k=t*1558
        v=radial.excess(k)/(R(t)/64-R(k)/100000)
        assert v>0 and v<iv.exp(-R(c)/10),(t,v)
        print('passive t, negative log, round',t,float((-iv.log(v)).a),c/10)
def active():
    iv.dps=50
    c={0:0}
    rates=[]
    j=R(0)
    for a,b,h,q in zip(grid,grid[1:],levels,levels[1:]):
        rate=F(q-h,10*(b-a))
        assert rate>1 and (not rates or rates[-1]>=rate)
        rates.append(rate)
        j+=(iv.sqrt(R(q-h)/10)-iv.sqrt(R(b-a)))**2
        lo=math.floor(1000*float(j.a))-1
        assert R(lo)/1000<j
        c[b]=lo
        print('active t, log cost lower',b,lo/1000)
    assert c[330]>=165700
    return c
def large():
    iv.dps=50
    c=R('92.8')-iv.log(2)
    t=R(10)
    hit=iv.exp(-(iv.sqrt(c)-iv.sqrt(t))**2)
    excess=R('28.4')*hit+R('1e-18')
    k=41
    gauss=iv.sqrt(2*t)*iv.exp(-k*k/(4*t))/iv.sqrt(2*iv.pi)/(1+k*k/(2*t))
    high=R(4)/3*(excess+iv.sqrt(2*hit*excess)+gauss)+4*excess+iv.exp(-42)/3
    print('joint hit, clock excess, normal excess, direction log tail',
          *[float(z.b) for z in (hit,excess,gauss,high)])
    assert R(4)/3*(10+k)+4*10+14<R('122.00001')
    assert F(4,3)*(10+k)+4*10+14==122
    assert high<R('4e-16')
    return high
def square(a,b,n):
    v=R(b)/2
    assert b<2*(n+2)
    return iv.exp(-R(a)/2)*v**(n+1)/math.factorial(n+1)/(1-v/(n+2))
def find(a,b,c,quota):
    mass=iv.exp(-R(c)/1000)
    def loss(n):
        sq=square(a,b,n)
        return sq+2*iv.sqrt(sq*mass)
    l,h=b//2,1024
    assert loss(h)<quota
    while l+1<h:
        n=(l+h)//2
        if loss(n)<quota:h=n
        else:l=n
    return h,loss(h)
def plan(c):
    iv.dps=50
    delta=iv.exp(-R(c[330])/1000)
    hin=0
    for a,b in zip(grid,grid[1:]):
        n,v=find(a,b,c[a],iv.exp(-164))
        hin=max(hin,n)
        print('bucket',a,b,'root degree',n,'density degree',2*n,'L1 upper',float(v.b))
        delta+=v
    print('largest degree, per orientation L1, log',2*hin,delta.b,(-iv.log(delta)).a)
    assert delta<iv.exp(-160)
    return delta
def budget():
    assert __debug__
    passive()
    c=active()
    tail=large()
    d=plan(c)
    err=(122+iv.exp(122))*d
    whole=err+tail+iv.exp(-122)
    print('directional lower error, upper error',err.b,whole.b)
    assert err<R('4e-17') and whole<R('5e-16')
if __name__=='__main__':budget()
