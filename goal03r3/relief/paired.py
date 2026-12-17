"""Opposite-sign lower density floor on passive camera fibers. No new risk."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from envelope import (F,excess,root,home,rate,cost,design,pay,thermal,survival,grid,iv,R,rr,end,hull,gexp)
import numpy as np
import json,sys

def strikes():
    # existing strikes plus a finer low-end mesh, deterministic clock/h choices
    for i,z,t,h,*_ in design():
        yield z,t,h
    for j,y in enumerate((210,222,234,246,258,270,282,294,303,325,353,378,401,438,484,530,585,660,740,830,945)):
        if j<9:t=F(1770+52*j,10000)
        else:
            t=F(min(design(),key=lambda x:abs(x[1]*100-y))[2])
        yield F(y,100),t,F('.12')

def prices(N):
    w,m,M=survival.load()
    iv.dps=46
    tail=F(9**9,10**10)*F('2.559')**10/10**9
    delta=F('3.26155e-8')
    out={}
    for z,t,h in strikes():
        p,d,a=cost(z,h,t/4,w,m,N)
        value=p+rate(z,h)*excess(t)/4+tail+delta
        out[z]=min(value,out.get(z,1))
        print('positive',float(z),float(t),float(h),float(value),float(d),flush=True)
    return out

def profile(bound,J,simple=True):
    iv.dps=46
    old={v['i']:F(v['H']) for v in json.loads((root/'label/report.json').read_text())['grid']}
    assert min(old)==290 and max(old)==4000
    # Select a candidate. No floating proposal is used before verification.
    g=sorted({x for x,y,u,v,_ in grid if F('.175')<=x<=F('.84')})
    g=g[::5] if simple else g
    tt=[(t,excess(t)) for t in g]
    table=np.array([(float(t),float(v)) for t,v in tt])
    t,ex=table[:,0,None,None],table[:,1,None,None]
    strikes=sorted(bound)
    z=np.array(list(map(float,strikes)))[None,:,None]
    C=np.array([float(bound[k]) for k in strikes])[None,:,None]
    left=C+z*ex
    right=left.transpose(0,2,1)
    k=z.transpose(0,2,1)
    out=dict(old)
    for i in range(205,901,5 if simple else 2):
        l=np.exp(i/100-2*t)
        x=l-z*k
        lam=(z/(np.sqrt(l)+np.sqrt(np.maximum(0,x))))**2
        val=np.where(x>1e-6,left+right*lam,np.inf)
        a,b,c=np.unravel_index(val.argmin(),val.shape)
        if not np.isfinite(val[a,b,c]):continue
        r,V=tt[a]
        j,d=strikes[b],strikes[c]
        l0=iv.exp(R(i)/100-2*rr(r))
        assert l0>rr(j*d)
        m=(rr(j)/(iv.sqrt(l0)+iv.sqrt(l0-rr(j*d))))**2
        u=bound[j]+j*V+end(m)*(bound[d]+d*V)
        out[i]=min(u,out.get(i,1))
        if i%10==0:
            print('H',i,float(j),float(d),float(r),float(m.b),float(V),float(u))
    gexp.update({i:iv.exp(R(i)/100) for i in out})
    pts=hull(out)
    assert pts[4000]==old[4000]
    points=[(R(i)/100,rr(h)) for i,h in sorted(pts.items())]
    L=pay.profiles(points)['JS']
    p,i,c,b=min((end(c*rr(J)+b),i,end(c),end(b)) for i,(c,b) in L.items())
    print('Cauchy signs',len(pts),'kink',i,'slope,offset,total',*map(float,(c,b,p)))
    return dict(upper_b=p,kink100=F(i),coefficient=c,offset=b)
def price(N,J):
    print('N,JS',float(N),float(J))
    out=profile(prices(N),J)
    out.update(n48=N)
    return out
def from_rms(e,o,J):
    return price(end(thermal.n48(e,o)),J)
if __name__=='__main__':
    if len(sys.argv)==4:print({k:float(v) for k,v in from_rms(*map(F,sys.argv[1:])).items()})
    else:
        assert sys.argv[1:]==['demo']
        print('diagnostic only')
        print({k:float(v) for k,v in price(F('.025'),F('.0025')).items()})
