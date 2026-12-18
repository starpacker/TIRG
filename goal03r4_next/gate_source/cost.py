"""Scalar bounds. The design screen uses exactly the same conditional geometry as the receipt."""
from engine import *
from scipy.special import ndtr
def prices(raw,guard=True):
    # Design of outward rounding. Rows outside the numerical budget are separate.
    W,q,mu,a,b,z,C,J,L,c2,c3,c4=raw[:,:12].T
    t=-mu/np.maximum(a,1.e-12)
    err=1. if guard else 0.
    q=np.minimum(.55/32,q+err*1.e-9)
    Z=np.exp(W+err*1.e-7)
    B=np.abs(t)
    p=ndtr(-t)
    d=np.exp(-t*t/2)/np.sqrt(2*np.pi)
    t2=t*t
    m=d*(c2*t+c3*(t2-1)+c4*t*(t2-3))
    mm=d*(c2*(t2+1)+c3*t*t2+c4*(t2*t2-2*t2-1))
    A=mu*p+a*d+m-err*1.e-6
    V=p*(mu*mu+a*a)+(2*mu*a+t*a*a)*d+2*(mu*m+a*mm)+b*b+err*1.e-6
    A=np.maximum(A,0)
    V=np.maximum(V,A*A)
    # Elementary rational lower (1-exp(-u))/u >= 1/(1+u/(2+...)) or Taylor.
    x=V/np.maximum(A,1.e-30)
    floor=A*np.maximum(1/(1+x),1-x/2+x*x/6-x*x*x/24)
    r=np.maximum(0.,floor-err*1.e-7)
    y=np.maximum(a-err*1.e-7,1.e-12)
    upper=np.minimum(1.,p+.399*z/y+.764*np.hypot(L,C)/y+
                   .121*((b+J/np.sqrt(2))**2+C*C+z*z)/(y*y)+err*1.e-5)
    k=upper-r
    good=(B<=4)&(a>.025)&(a<.4)&(r>.001)&(k>0)&(q>1.e-6)&(np.max(abs(raw[:,2:]),1)<.5)
    allcols=[]
    for arm in range(2):
        n,g,u,v=raw[:,12+4*arm:16+4*arm].T
        g=g+err*1.e-8
        mu0=abs(u)+v+err*1.e-8
        G=np.hypot(g,mu0)
        vis=np.minimum(q,np.maximum(0.,q-n+err*1.e-9))
        hidden=q-vis
        me=(vis+hidden*.25)/(1-q*q/6)
        mo=(vis**2+vis*hidden/2+hidden**2/9)*.5/(1-q*q/12)
        # Noncentral shifts. The difference between squared norms is a polynomial starting at q.
        po=2+4.62*q+1.31*q*q
        pe=4+3.267*q
        meanq=vis+hidden/3
        delta=.5*np.exp(q)*meanq*(2*G*g*pe+g*g*(po**2+q*pe**2))
        ao=G**2*(1+.5*meanq*q/(1-q*q/12))+delta
        ae=G**2*meanq/(1-q*q/6)+delta
        ro=(k*mu0+g*.5+G*np.sqrt(mo))**2/np.maximum(r,1.e-20)
        re=G**2*me/np.maximum(r,1.e-20)
        allcols.append(np.stack((ao,ae,ro,re),1))
    both=np.stack(allcols,axis=1)
    return Z,q,r,good,both
def screen(n):
    fn,clean=prepare()
    rng=np.random.default_rng(52341)
    try:
        batch=4096
        tic=time.perf_counter()
        rows=[]
        for j in range(n//batch):
            x=rng.standard_normal((batch,123))/np.sqrt(Q+.6)
            t=fn(x)
            rows.append(t)
        raw=np.vstack(rows)
        print('us',1.e6*(time.perf_counter()-tic)/n)
        for guard in (False,True):
            W,q,r,good,cost=prices(raw,guard)
            w=W/W.sum()
            a,b,c,d=np.max(cost,1).T
            f=good&(a<1.e-5)&(b<3.e-7)&(c<.00012)&(d<2.e-6)
            print('core',good.sum(),f.sum(),w[~f].sum(),n,r.min(),np.sum(r<.001))
            for k,x in zip(['a.odd','a.even','r.odd','r.even','both.odd','both.even'],[a,b,c,d,a+c,b+d]):
                print(k,'avg, L1.5, L2, max, filtered mean, peak')
                print(' ',*[float((w@x**p)**(1/p)) for p in (1,1.5,2)],x.max(),(w*f)@x,x[f].max())
            m=np.argmax(c)
            print('highest odd',raw[m],r[m],good[m])
    finally:
        clean()
if __name__=='__main__':
    screen(65536)
