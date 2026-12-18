"""Exact-discrete sign pairing for the even camera's log-density tail."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
import sys
from mpmath import iv
from mpmath.libmp import to_rational
home=Path(__file__).resolve().parent
root=home.parent
sys.path[:0]=[str(root/'source_fix'),str(root/'gate_fix')]
import rebase
cal=rebase.install()
import low
from low import cap,law
import normal
assert cal.grid is law.grid and cap.here==root/'gate_fix'
sys.path.insert(0,str(root/'relief'))
import survival
R=iv.mpf
iv.dps=43
def rr(x):
    if hasattr(x,'_mpi_'):return x
    q=F(x)
    return R(q.numerator)/q.denominator
def end(x):
    return F(*to_rational(x._mpi_[1]))
def Q(x):
    if x>16:return R([0,'1e-56'])
    if x<-16:return R(['.9999999999999999999999999999999999999',1])
    v=normal.grid_up(x)
    assert R(v-4)/normal.step<=x<=R(v)/normal.step
    # Taylor with sup |Q''| < 1, on a 1e-7 grid.
    y=R(v)/normal.step
    return normal.cdf(v)+(y-x)*phi(y)+R(['-1e-13','1e-13'])
def phi(x):return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)
def node(y,k,l):
    if not y:return R(0)
    y,k,l=map(rr,(y,k,l))
    v=iv.sqrt(2*l)
    t=iv.exp(k+l)/y
    assert t>1 or t<1
    u=iv.log(t+iv.sqrt(t*t-1)) if t>1 else R(0)
    b=iv.log(y/2)-l-k
    def prob(j):return Q((u-j*2*l)/v)
    value=sum((b-1+j*2*l)*prob(j)+v*phi((u-j*2*l)/v) for j in (-1,1))
    # exp(S)(1+x)log(1+x), x=exp(-2S), S>=0.
    for j,c in [(-1,1),(-3,F(1,2)),(-5,F(-1,6)),(-7,F(1,12))]:
        value+=rr(c)*iv.exp((j*j-1)*l)*prob(j)
    folded=y*value+2*iv.exp(k)*prob(0)
    a=(iv.log(y)-k+l)/v
    single=y*((a*v-1)*Q(-a)+v*phi(a))+iv.exp(k)*Q(v-a)
    out=min(folded.b,single.b)
    assert out>=0
    return out
scale=10**12
@lru_cache(None)
def histogram():
    w,m,M=survival.load()
    return [(int(x),int(z)) for x,z in zip(w,m) if z],int(M)
def points(k,l):
    # y in units of 0.01. A dense grid is needed only at low fields.
    grid=[*range(0,220,2),*range(220,520,5),*range(520,1800,10),
          *range(1800,4500,25),*range(4500,12001,50)]
    return [(y,ceil(scale*end(node(F(y,100),k,l)))) for y in grid]
def sup(rows,beta,k,limit):
    data,M=histogram()
    b=beta*scale/10**4
    assert b.denominator==1 and b>0
    b=int(b)
    assert F(rows[-1][0],100)>=10+(limit-k)/(2*beta)
    total=0
    for w,num in data:
        assert 0<=w<=1000
        best=0
        x,s=rows[0]
        a=s-b*(x-w)**2
        for y,v in rows[1:]:
            c=v-b*(y-w)**2
            best=max(best,c)
            q=b*(y-x)**2
            h=c-a+q
            if 0<h<2*q:
                best=max(best,a+(h*h+4*q-1)//(4*q))
            x,a=y,c
        total+=best*num
    return F(total,M*scale)

def excess(t):
    for x,y,u,v,_ in cal.grid:
        if x<=t<=y:
            return ((y-t)*u+(t-x)*v)/(y-x)
    raise ValueError(t)

def late(l,r):
    # r bounds every unnormalised density error over steps 48..63.
    assert 0<l<F('.225')
    w=rr(excess(4*l)/4)
    h=R('.225')-rr(l)
    return (R('2.559')*h**R('.1')*w**R('.9')+rr(r)*iv.sqrt(h*w)).b

def radius(even,odd):
    z=iv.exp(R('.9')/32)
    x=(rr(even)+R('.000005126'))**2+(rr(odd)+R('.000006847'))**2
    return end(iv.sqrt(64*x*(z**63-1)/(z-1)))
@lru_cache(None)
def remote(k):
    # The original 338/340 active tail at this exact index was repriced
    # in gate_fix/chain. No 053 estimate enters the corrected event.
    j=1250
    return end(cap.option(rr(k),cap.x(j),n=2048)+cap.table[j][0])
def forward(k,l,N,r,betas):
    limit=F('5.8')
    assert F(0)<k<limit
    rows=points(k,l)
    values=[]
    for b in betas:
        a=sup(rows,b,k,limit)
        values.append((a+b*N*N,b,a))
    best,b,nom=min(values)
    clip=(limit-k)*(F(9**9,10**10)*F('2.559')**10/10**9+F('3.26155e-8'))
    post=end(late(l,r))
    high=remote(limit)
    total=best+clip+post+high
    print('k,l,beta,base,prep,clip,post,high,forward',
        *map(float,(k,l,b,nom,b*N*N,clip,post,high,total)),flush=True)
    return total
if __name__=='__main__':
    assert sys.argv[1:]==['--test']
    print('synthetic N,r')
    print('last',end(cap.x(1250)),remote(F('5.8')))
    for k in map(F,('1.02','1.15','1.25','1.317472','1.4')):
        forward(k,F('.075'),F('.021'),F('.035'),[F(i,100) for i in (4,5,6,7,8,9,10,12,14)])
