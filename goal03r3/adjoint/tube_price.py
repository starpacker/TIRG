"""Distribution prices using the same frozen ranks as price.py. No new events."""
from price import *
import tube
from tube import iv,R
from math import comb
def check_m():
    from itertools import product
    ks=[9*sum(i*i for i in s) for s in product(range(-3,4),repeat=3) if sum(i*i for i in s)<=9]
    assert len(ks)==123
    tr=sum(R(1)/(k+2) for k in ks)
    linear=[((1-iv.sqrt(1-R('.002')*(k+2)))*1000-k-1)/iv.sqrt(R(k+2)) for k in ks]
    assert all(abs(v)<R('.71') for v in linear)
    slopes=[R('.887'),R('.71')]
    centers=[R('2.4'),R('4.5')]
    assert slopes[0]**3>R('.697')
    phi=iv.exp(R(-8))/iv.sqrt(2*iv.pi)
    moments=[1-2*tube.norm.cdf(4*tube.norm.step)]
    for j in (2,4,6):
        moments.append((j-1)*moments[-1]-2*4**(j-1)*phi)
    for p,c,s,limit in zip((6,2),centers,slopes,(15*tr**3,sum(v*v for v in linear))):
        low=sum(comb(p,i)*c**(p-i)*s**i*moments[i//2] for i in range(0,p+1,2))
        if c<4*s:low-=(4*s-c)**p
        assert low>limit
        print('one-dimensional lower, moment upper',float(low.a),float(limit.b))
    assert 2*tube.norm.cdf(55000000)<R('4.e-8')
    shift=iv.sqrt(R('.0005'))*((centers[0]+R('5.5')*slopes[0])**3/6+centers[1]+R('5.5')*slopes[1])
    print('shift upper',float(shift.b))
    assert shift<R('1.63')
def tubeprices(top):
    check_m()
    p=np.array([certify(int(k)) for k in ranks],object)[:,None]
    t,a=grids.T
    ps=tube.grid(p,t,a,m=F('1.63'),extra=F('4e-8'))
    # retain end-radius tests if more favorable
    for i,k in enumerate(ranks):
        for j,(t,b) in enumerate(grids):
            p0=qfun(shift(int(k),float(b))+F(float(t)))[1]
            ps[i,j]=min(ps[i,j],float(np.nextafter(float(p0),np.inf)))
    out=[]
    for col in range(2):
        points=[(F(float(top[i,col,j])),F(float(ps[i,j])),(float(t),float(b),int(k)))
            for i,k in enumerate(ranks) for j,(t,b) in enumerate(grids)]
        total=last=F(0)
        best=(F(1000),)
        cur=F(1)
        for v,p,index in sorted(points):
            total+=(v-last)*cur
            last=v
            if p<cur:
                cur=p
                tail=far(p)
                a=(total+tail,index,float(v),float(p),float(total),float(tail))
                if a<best:best=a
        assert len(best)>1
        out.append(best[0])
        print('tube column, upper, (t,b,k), cutoff, prob, area, far',col,float(best[0]),*best[1:])
    return out
if __name__=='__main__':
    if '--test' in sys.argv:
        top=np.zeros((len(ranks),2,len(grids)))
    else:
        top=np.load(here/'upper.npz')['top']
    tubeprices(top)
