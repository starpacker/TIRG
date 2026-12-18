"""Four-step edge and time contraction on the original passive chain."""
from orbit import *
import tails
import projected
import mixed
@lru_cache(None)
def calibrated(y,g):
    return gate(y,g,0)
def prices(show=True):
    ev=[]
    for y,g in [('4.8',225),('5',235),('5.2',245),('5.4',250),('5.5',255),('5.6',265),('5.7',275),('5.8',285),('5.9',295)]:
        r,p=calibrated(y,g)
        eps=4*p
        f=fourth(r,R('.44'))
        m=matrix(r,R('.84'),R('.30'))
        extra=tails.addenda(r,eps,False)
        hit=s(eps*sum(comb(4,k)*mass.eighth(mass.rows(k)) for k in range(1,5)))
        F0=(s(s(f+hit))+extra)**2
        G0=(s(m+s(hit))+extra)**2
        ev.append((F0.b,G0.b))
        if show:display('y,g,r,4p,major,HS,extra,edge²,conditional',y,g,r,eps,f,m,extra,F0,G0)
    f,g=map(min,zip(*ev))
    total=(1+s(R(2)))*s(f*f+g*g)/8
    if show:display('best fourth, covariance, orbit',f,g,total)
    return total.b
def quote():
    import json
    path=root/'goal03r3/joint.txt'
    data=json.loads(path.read_text(encoding='utf8').strip().splitlines()[-1])
    N=W.M.C.n48(F(data['prep']['even']),F(data['prep']['odd']),False)
    rows=radii.frontier(N,False)
    r=max(row[1] for row in rows)
    v=radii.support(N,False)
    assert r<R('.213')
    n=prices()
    avg=projected.price(False,mixed.grad)
    extra=noise.cost(r,v,False)
    true=noise.lift(avg,n,r,v)+extra+R('.48')**2*R('3.26155e-8')
    assert true>0 and avg<R('3.671028e-6') and n<R('1.404362e-5')
    mu=R('8.43205617026e-6')
    assert R('.48')*mu<true
    kl=(2*mu**2/true).a
    display('passive, L4 price, r, v, readout, second, KL with new mean',avg,n,r,v,extra,true,kl)
    cap=R('5.5140327321e-6')
    low=R('2.5788592383e-5')
    assert true<cap and kl>low and 2*mu**2/cap>low
    display('drop in W_R with fixed other inputs',2*iv.log(low/R('2.1169334223e-5')))
    W.M.rebase.guard()
if __name__=='__main__':
    assert __debug__
    iv.dps=45
    quote()
