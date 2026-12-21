"""Fixed-point upper envelopes. Uses archived joint moments, no sample inputs."""
from fractions import Fraction as F
from math import isqrt,ceil
from pathlib import Path
import sys,json
import numpy as np
assert __debug__
base=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(base/'dual_cv_review'))
from late import N,rr,grid
assert N==10**24
raw={}
for path in ('force_cv/costs','channel/rates'):
    tab=json.loads((base/(path+'.json')).read_bytes())
    for k,v in tab['bounds'].items():
        raw[F(k),F(tab['shift'])]=F(v['cost'])
sources={
    '2,2':{'24/5':113,'8a':'5.7','6':327,'10':'.105','12':'.00126','14':'.0000001'},
    '2,3':{'4':'9.25','24/5':'69.28','6':'13.88','14':'.00000004'},
    '3/2,3':{'24/5':'36.23','6':'6.7','12':'.0000213','14':'.00000024'},
    '5/3,5/2':{'24/5':'121.82','8a':'4.8','6':'101.67','12':'.000667','14':'.0000001'},
    '2,1':{'8a':588,'6':4630,'8':'197.5','10':'24.5','12':'.00975','14':'.0002'}
}

def parse(key):
    ans=[]
    for name,w in sources[key].items():
        k=F(name.rstrip('a'))
        e=F(1,10) if 'a' in name or '/' in name or k==4 else F(1)
        ans.append((k,e,F(w)))
    return ans

def iroot(x,n):
    if not x:return 0
    if n==1:return ceil(x)
    if n==2:return isqrt(ceil(x)-1)+1
    y=ceil(x)
    lo=0
    hi=1<<((y.bit_length()+n-1)//n)
    while hi-lo>1:
        z=(lo+hi)//2
        if z**n<y:lo=z
        else:hi=z
    assert (hi-1)**n<y<=hi**n
    return hi

def lower_tangent(x,m,k):
    if not m:return F()
    c=1+k*(x/m-1)
    assert c>=0
    if k.denominator==1:return m**int(k)*c
    h=iroot(m**k.numerator*N**k.denominator,k.denominator)
    return F(h-1,N)*c

def knots(prices):
    pts=[F(i,40) for i in range(41)]
    while pts[-1]<64:
        x=pts[-1]
        pts.append(min(F(64),F(ceil(x*F('1.045')*1000),1000)))
    penalties=[]
    for i,s in enumerate(pts):
        line=[]
        for m in [i-1,i]:
            if not 0<=m<len(pts)-1:continue
            x,y=pts[m:m+2]
            center=(x+y)/2 if y-x<=x*F(2,13) else x
            h=[(e,w*lower_tangent(s,center,k)) for k,e,w in prices]
            line.append((sum(e*v for e,v in h),9*sum(v for e,v in h)))
        penalties.append(tuple(min(c) for c in zip(*line)))
    assert all((x*N).denominator==1 for x in pts)
    return pts,penalties

def display(x):
    y=ceil(x*10**17)
    return str(y//10**17)+'.'+str(y%10**17).zfill(17)

def solve(key):
    p,l=map(F,key.split(','))
    q=p/(p-1)
    a=(6-2*l/p)*q
    d=a+q
    assert d.denominator==1 and q>=2 and a>=1
    d=int(d)
    prices=parse(key)
    fee=sum(w*raw[k,e] for k,e,w in prices)
    h14=sum(w*e for k,e,w in prices if k==14)
    # For s>=64 inside g<=6,z<=3.4, both arguments <= (9/8)s.
    assert h14*64**(14-d)>=F(9,8)**d/6
    pts,penalties=knots(prices)
    Gw,gt=grid(1,60)
    Zw,zt=grid(6,34)
    assert d<=12
    remote=(gt+zt)*72**d
    gridtop=np.zeros((61,35),dtype=object)
    angles=[F(i,100) for i in range(101)]
    for left,right in zip(angles,angles[1:]):
        X,Y,charge=[],[],[]
        for s,(f,g) in zip(pts,penalties):
            v=rr((1-left*left)*s*s)
            w=int(s*right*N)
            assert F(w,N)==s*right
            xx=[]
            for i in range(61):
                x=v+i*(N//10)
                u=x**a.numerator
                b=N**(a.numerator-a.denominator)
                xx.append(iroot(-(-u//b),a.denominator))
            yy=[]
            for i in range(35):
                z=w+i*(N//10)
                y=z**(2*q.numerator)
                r=N**(2*(q.numerator-q.denominator))*6**q.numerator
                yy.append(iroot(-(-y//r),2*q.denominator))
            X.append(xx)
            Y.append(yy)
            charge.append(((f+left*left*g)*N**2)//1)
        x,y,h=(np.array(v,dtype=object) for v in (X,Y,charge))
        assert type(x[0,0]) is int and type(y[0,0]) is int
        val=x[:,:,None]*y[:,None,:]-h[:,None,None]
        gridtop=np.maximum(gridtop,val.max(axis=0))
    body=F(sum(Gw[i]*Zw[j]*gridtop[i,j] for i in range(61) for j in range(35)),N**4)
    cost=body+remote+fee
    norm=F(iroot(cost**q.denominator*N**q.numerator,q.numerator),N)
    return dict(p=str(p),l=str(l),q=str(q),a=str(a),degree=d,angles=len(angles)-1,knots=len(pts),
                multipliers=[list(map(str,v)) for v in prices],fee=display(fee),integral=display(body),
                remote=display(remote),moment=display(cost),norm=display(norm))

if __name__=='__main__':
    key=sys.argv[1] if len(sys.argv)>1 else '2,2'
    print(json.dumps(solve(key),indent=2))
