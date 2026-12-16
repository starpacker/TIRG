"""Reference and clipping experiments for the conditional quadrature."""
from focus import *
def adjusted(env,raw,scale,rad,verbose=False,override=None):
    coeff,wt,slope,ell=raw
    power=(scale[:,None]**np.arange(25)).T
    values=(coeff.reshape(-1,25)@power).reshape(len(wt),-1,len(scale))
    (_,_,d2,f2,df,r,s,_,L,dL,p0,p1,p2,j0,j1,de,T,G,W1,W2,U2,C,me,mo,
     ze,zeo,ge,geo,zoe,zo,goe,go,sc)=values.transpose(1,0,2)
    def sq(x,y):return lin2*x*x+2*lin3*x*y+lin4*y*y
    d0=.5*sq(T,G)
    h1=lin1*W1+lin2*W2
    h2=lin1*U2+.5*sq(W1,W2)
    le,lo=.293322,.337646
    ap=.00025*f2
    bp=.00025*d2
    aa=.0005*df
    loss=.082*(ap/cost)**2
    B1=np.exp(1/alpha0)*(1+alpha0*(ap+bp))
    t=r+ap+bp
    z=s+aa
    eps=.00457+dL+.074*(L/1.5)**8
    cut=np.maximum(.06,lam-np.exp(np.minimum(0,ell[:,None]))+de)
    ce=cut+lam*(ap+bp+.5*(t*t+z*z))
    co=cut*z+lam*(aa+z*(t+.5*z))
    med=goe+le*(p0*h2+p1*h1+p2*1.005)
    mod=geo+lo*p1*C
    if override is not None:
        d0,eps,ce,co,z,B1,loss,me,mo=override(d0,eps,ce,co,z,B1,loss,me,mo)
    pe=eps*(p0+p2)+j0
    po=eps*p1+j1
    ds=np.stack((me,le*p0*d0,med,B1*le*pe,B1*le*z*po,B1*ce*ze,B1*co*zoe),1)
    dr=np.stack((mo,lo*(p1*(d0+h2)+(p0+p2)*h1),loss*mod,B1*lo*po,B1*lo*z*pe,B1*ce*zo,B1*co*zeo),1)
    ew=np.sqrt(np.exp(np.minimum(1.5,wt[:,None]+slope[:,None]*rad+.25*rad**2))/1.273)*1e6
    if verbose:return np.stack((ds,dr),1)*ew[:,None,None]
    return np.stack((ds.sum(1),dr.sum(1)),1)*ew[:,None]
def show(raw):
    env=Layout()
    t=np.array([0.,.2,.5,.85,1.15,1.5,2.,2.5,3.,4.,5.,6.])
    b=np.array([1.,1.,1.2,1.4,1.6,1.8,2.,2.15,2.3,2.45,2.6,2.75])
    z=adjusted(env,raw,t/b,t,True)
    for j in range(2):
        c=z[:,j].transpose(2,0,1)
        print('parity',j,'dominant terms')
        for i,h in enumerate(c):
            y=h.sum(1)
            ix=np.argsort(-y)
            print('t=%5.2f  %9.1f %9.1f '%(t[i],y[ix[0]],y[ix[9]]),np.round(np.mean(h[ix[:10]]/y[ix[:10],None],0)*100,1))
def test(n,mode):
    raw=read(range(n))
    print('n',len(raw[0]))
    show(raw)
    if mode==1:calc(raw,f=adjusted)
    if mode==2:
        def toy(d0,eps,ce,co,z,B1,loss,me,mo):
            return d0*.1,eps,ce,co,z,B1,loss,me,mo
        calc(raw,f=lambda *x:adjusted(*x,override=toy))
if __name__=='__main__':test(*map(int,sys.argv[1:]))
