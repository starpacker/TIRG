"""Support costs for the pure hidden finite-shift source. Products on both arms together."""
from engine import *
from scipy.special import ndtr
cap=np.array([6.e-6,6.e-8,8.e-5,8.e-7])
B=.55/32
def measures(x,raw):
    # Hard comparisons select a proof branch only. No claim that every row inside is good.
    logw,q,m,a,b,z,C,J,L,c2,c3,c4=raw[:,:12].T
    t=-m/np.maximum(a,1.e-12)
    core=(abs(t)<=4)&(a>.025)&(a<.40)&(logw>=-25)&(logw<.541)&(np.max(abs(raw[:,2:]),1)<.5)
    core&=(np.sum(x*x,1)<35.99)&(q>1.e-6)
    # Outside the proved region use global caps, evaluated without any divisions.
    good=np.flatnonzero(core)
    W=np.full(len(x),1.717)
    r=np.zeros(len(x))
    mat=np.tile(cap,(len(x),1))
    theta=np.full(len(x),B)
    if len(good)==0:return W,theta,r,core,mat
    logw,q,m,a,b,z,C,J,L,c2,c3,c4=raw[good,:12].T
    t=t[good]
    p=ndtr(-t)
    d=np.exp(-t*t/2)/np.sqrt(2*np.pi)
    t2=t*t
    U1=d*(c2*t+c3*(t2-1)+c4*t*(t2-3))
    U2=d*(c2*(t2+1)+c3*t*t2+c4*(t2*t2-2*t2-1))
    A=np.maximum(0.,m*p+a*d+U1-2.e-6)
    T=p*(m*m+a*a)+(2*m*a+t*a*a)*d+2*(m*U1+a*U2)+b*b+5.e-6
    T=np.maximum(T,A*A)
    x0=T/np.maximum(A,1.e-30)
    R=np.maximum(0.,A*np.maximum(1/(1+x0),1-x0/2+x0*x0/6-x0*x0*x0/24)-1.e-7)
    R=np.where(A>=1.e-6,R,0.)
    y=a-1.e-7
    z=z+2.e-7
    C=C+2.e-7
    J=J+2.e-7
    b=b+2.e-7
    L=L+2.e-7
    upper=np.minimum(1.,p+.399*z/y+.764*np.hypot(L,C)/y+
                   .121*((b+J/np.sqrt(2))**2+C*C+z*z)/(y*y)+1.e-5)
    k=upper-R+1.e-10
    w=np.minimum(1.717,np.exp(logw+2.e-7))
    q=np.minimum(B,q+2.e-9)
    theta[good]=q
    W[good]=w
    r[good]=R
    ok=(R>.001)&(k>0)
    g4=[]
    for arm in range(2):
        n,g,u,v=raw[good,12+4*arm:16+4*arm].T
        g=g+4.e-8
        mu=abs(u)+v+6.e-8
        G=np.hypot(g,mu)
        vis=np.minimum(q,np.maximum(0.,q-n+2.e-9))
        hidden=q-vis
        se=(vis+hidden*.25)/(1-q*q/6)
        so=(vis**2+vis*hidden/2+hidden**2/9)*.5/(1-q*q/12)
        po=2+4.62*q+1.31*q*q
        pe=4+3.267*q
        meanq=vis+hidden/3
        delta=.5*np.exp(q)*meanq*(2*G*g*pe+g*g*(po**2+q*pe**2))
        ao=G**2*(1+.5*meanq*q/(1-q*q/12))+delta
        ae=G**2*meanq/(1-q*q/6)+delta
        ro=(k*mu+g*.5+G*np.sqrt(so))**2/np.maximum(R,.001)
        re=G**2*se/np.maximum(R,.001)
        g4.append(np.stack((ao,ae,ro,re),1))
    values=np.sqrt(w)[:,None]*np.maximum(*g4)*(1.+1.e-8)+1.e-21
    mat[good]=np.where(ok[:,None],np.minimum(cap,values),cap)
    core[good]=ok&(values<cap).all(1)
    return W,theta,r,core,mat
def tests(x,raw):
    W,q,r,ok,y=measures(x,raw)
    shift=np.array([8.e-8,0,1.e-6,0])
    # 4 raw means, 4 squares, 4 shifted squares, 1 switch-probability bound
    a=np.sqrt(W)[:,None]
    return np.column_stack((y*a/(cap*np.sqrt(1.717)),(y/cap)**2,
                    (np.maximum(0.,y-a*ok[:,None]*shift+3.e-7*cap)/cap)**2,
                    (~ok)*W/1.717)).clip(max=1),ok
def check():
    f,clean=prepare()
    try:
        rng=np.random.default_rng(7365143)
        raw=[];core=[];y=[]
        tic=time.perf_counter()
        for _ in range(32):
            x=rng.standard_normal((4096,123))/np.sqrt(Q+.6)
            t=f(x)
            a,c=tests(x,t)
            raw.append(t)
            core.append(c)
            y.append(a)
        r=np.vstack(raw)
        m=np.vstack(y)
        c=np.hstack(core)
        print('rows, us, outside',len(r),1.e6*(time.perf_counter()-tic)/len(r),(~c).sum())
        print('mean & peak normalized tests')
        for a,b in zip(m.mean(0),m.max(0)):print(a,b)
        print('mean raw costs, L2, shifted L2',m.mean(0)[:4]*cap*np.sqrt(1.717)/.62632568,
                  cap*np.sqrt(m.mean(0)[4:8]/.62632568),cap*np.sqrt(m.mean(0)[8:12]/.62632568))
        print('outside first 3',r[~c][:3])
    finally:clean()
if __name__=='__main__':check()
