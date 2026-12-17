"""Camera testing tails with a projected first-frame call and an unweighted put."""
import os,sys,json
from fractions import Fraction as F
from pathlib import Path
from mpmath.libmp import to_rational
home=Path(__file__).resolve().parent
root=home.parent
def addpath(s):sys.path.insert(0,str(root/s))
addpath('clock')
from calendar_bound import grid
from positive import R,iv,rr,cost
addpath('label')
import pay
addpath('weakdual/spectrum')
import thermal
import survival
iv.dps=48
def end(x):
    return F(*to_rational(x._mpi_[1]))
def excess(t):
    for x,y,u,v,_ in grid:
        if x<=t<=y:
            assert 0<v<=u
            return ((y-t)*u+(t-x)*v)/(y-x)
    raise ValueError(t)
def rate(z,h):
    assert z>0 and 0<h<1
    return z*(1+h)**2/(2*h)
def put(s,z,h,t):
    v=iv.sqrt(2*rr(t))
    def node(k):
        x=rr(s)-iv.log(rr(k))
        y=rr(k)*pay.tail((x-rr(t))/v)-iv.exp(rr(s))*pay.tail((x+rr(t))/v)
        assert y>0
        return end(y)
    prices=[node(z*(1+h*F(i,4))) for i in range(-4,5)]
    main=sum((u+v)/16 for u,v in zip(prices[:-1],prices[1:]))
    return main+rate(z,h)*excess(t)
def design():
    for line in (home/'screen.txt').read_text().splitlines():
        i,z,t,h,u,r,*_=map(F,line.split())
        assert i==int(i)
        yield int(i),F(round(z*100),100),t,h,u,r
def hull(pts):
    # Delete nodes above a chord. This is optional, since we also retain the
    # full grid below as an alternative. It only selects a subset of upper prices.
    out=[]
    for i,g in sorted(pts.items()):
        while len(out)>=2:
            (a,u),(b,v)=out[-2:]
            if rr(u-v)*(gexp[i]-gexp[b])>rr(v-g)*(gexp[b]-gexp[a]):break
            out.pop()
        out.append((i,g))
    assert 0<out[0][0]<=290 and out[-1][0]==4000
    return dict(out)
gexp={}
def price(N,J):
    assert 0<=N<1 and 0<=J<1
    old={v['i']:F(v['H']) for v in json.loads((root/'label/report.json').read_text())['grid']}
    assert min(old)==290 and max(old)==4000
    allnodes=dict(old)
    w,m,M=survival.load()
    assert int(m.sum())==M
    iv.dps=48
    tail=F(9**9,10**10)*F('2.559')**10/10**9
    delta=F('3.26155e-8')
    print('N,J, M10 overflow, TV',*map(float,(N,J,tail,delta)))
    print('100s z t h u r || (positive inc. TV & excess, of which Young, negative, sum, old H) x 1e6 || 100alpha')
    for i,z,t,h,u,r in design():
        p,fee,aa=cost(z,h,t/4,w,m,N)
        p+=rate(z,h)*excess(t)/4+tail+delta
        q=put(F(i,100),z,r,u)
        print(i,*map(float,(z,t,h,u,r)),'|',*(round(float(v*10**6),6) for v in (p,fee,q,p+q,old.get(i,0))),'|',*aa,flush=True)
        allnodes[i]=min(p+q,allnodes.get(i,1))
    assert all(v>0 for v in allnodes.values())
    gexp.update({i:iv.exp(R(i)/100) for i in allnodes})
    def quote(pts):
        points=[(R(i)/100,rr(h)) for i,h in sorted(pts.items())]
        lines=pay.profiles(points)['JS']
        return min((end(c*rr(J)+b),i,end(c),end(b)) for i,(c,b) in lines.items())
    ans=[]
    for g in (old,allnodes,hull(allnodes)):
        u,i,c,b=quote(g)
        print('nodes,kink,C,intercept,total',len(g),i,*map(float,(c,b,u)))
        ans.append((u,i,c,b))
    u,i,c,b=min(ans)
    return dict(upper_b=u,kink100=F(i),coefficient=c,offset=b,n48=N)
def from_rms(e,o,J):
    return price(end(thermal.n48(e,o)),J)
if __name__=='__main__':
    if len(sys.argv)==4:print({k:float(v) for k,v in from_rms(*map(F,sys.argv[1:])).items()})
    else:
        assert sys.argv[1:]==['demo']
        print('diagnostic only')
        print({k:float(v) for k,v in price(F('.025'),F('.0025')).items()})
