"""Design for a weaker mass-reflection penalty, never used as a certificate."""
import sys,math, csv
import numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'goal03r3/visible/common'))
from pilot import fx,setup
def price(data,tau,pen,g=11,a=4,b=.17,x0=.79,n=80,k=480):
    W,A,m,v,o,w,j=data
    eta=np.exp(-.00096*k)
    r=tau*(1-1/pen)/A
    c=(tau-a*b*b)/A
    u=c-r
    inv=c/(1-m*m)
    la=1/np.expm1(1.37);aa=1+la;T=1.74
    vv=np.sqrt(1+2*la+la*la*np.cosh(T)**2)-la*np.cosh(T)
    t0=o/v
    f=fx(t0);D=t0*t0/(1-.4*t0*t0)
    fp=(.007+2*.034*D)*2*abs(t0)/(1-.4*t0*t0)**2
    H=(fx(1)-f-fp*(1-abs(t0)))/(1-abs(t0))**2
    h=(x0/v-1-np.log(x0/v))/(x0-v)**2
    c1=c+inv*(t0-m)**2-r*t0*t0-h
    c2=inv-r-H/x0**2
    off=abs(inv*(t0-m)-r*t0)
    det=c1*c2-off*off
    p=abs(1-1/v)/2
    q=fp/(2*x0)
    mid=v-1-np.log(v)+f+np.where((c1>.0001)&(det>.0001),(p*p*c2+2*p*q*off+q*q*c1)/det,10.)
    grid=np.linspace(0,x0,n+1)
    d=2*np.sqrt(b*eta)*A-b*w
    i=o-m*v; h=-b*(j-m*w)
    k0=.5*a/(A*(1+abs(m)))
    best=-100.
    ff=(fx(1)-fx(.5))/.75
    for lo,hi in zip(grid,grid[1:]):
        dd=((-vv*np.sqrt(lo)+np.sqrt(vv*vv*lo+4*la*aa))/(2*la))**2
        def loss(y):
            z=(tau*np.maximum(v-y,0)**2+a*np.maximum(d-y,0)**2)/A
            return y-1-np.log(max(1e-60,y))-z, -np.log(dd)+2*np.log(aa/(la+vv*np.sqrt(y/dd)))+(dd-y)*la/aa+y-1-z
        a1,b1=loss(lo);a2,b2=loss(hi)
        C=np.minimum(np.maximum(a1,a2),np.maximum(b1,b2))+(tau+a)*(hi-lo)**2/(4*A)
        k=np.where(d>=hi,k0,np.where(d>=hi-.08,.5*k0,0.))
        C+=np.where(d>=hi-.08,k0*(1+abs(m))**2*np.maximum(hi-d,0)**2,0.)
        l=inv+k-r
        M=0;top=-100
        for x in (lo,hi):
            center=(inv*(i+m*x)+k*(h+m*x)-r*o)/l
            M=np.maximum(M,abs(center))
            top=np.maximum(top,l*center**2-inv*(i+m*x)**2-k*(h+m*x)**2+r*o**2)
        def cut(f,f0):
            y=l*lo**2-f
            z=l*lo*M
            t=np.where(y>z,z/np.maximum(1e-19,y),1)
            return f0+f*t*t-l*np.maximum(lo*t-M,0)**2
        best=np.maximum(best,C+top+np.maximum(cut(4*fx(.5),0),cut(ff,fx(1)-ff)))
    d0=tau/pen-a*b*b
    g0=g/(2-1/pen)
    gh=d0*g0*g0-g0+.25/d0
    far=1.37+fx(1)+v+.25*A/d0-.5*A*(1-abs(m))*gh
    return np.array([np.mean(W*s)*1.e6/1.2929168 for s in (mid,np.maximum(best,mid),np.maximum(far,np.maximum(mid,best)))]),np.max(W*best),np.max(W*far)
def dynamic():
    C={int(i):int(j)/1e36/64 for i,j in csv.reader((root/'research338/excess.csv').open())}
    re=8*(.000103678605638+.495e-6);ro=8*(.000220365286921+.955e-6)
    rho=.11729;eps=2.194e-10
    for g in (5.,8.,10.,12.,16.,20.):
        M=[]
        for k in range(512,641,8):
            vec=np.exp(np.arange(48)*2*k/1e5)
            keys=list(C)
            h=C[k]
            gap=h*k/1e5+2*sum(C[i]*(j-i)/1e5 for i,j in zip(keys,keys[1:]) if i>=k)+20*C[4700]+1e-73
            for p in np.arange(1.01,1.23,.02):
                cc=vec[1:]
                pair=np.sqrt(2*np.arange(1,48)*gap)+(1-1/p)*np.sqrt(h)
                fees=2*g*g*(h/cc+cc*pair**2/(cc-1/p)**2)
                B=np.dot(cc,np.cumsum(fees))
                A=sum(vec)
                for beta in np.arange(.02,1/(p*max(vec)-1),.01):
                    w=np.mean(beta*vec**2/(1-beta*(p*vec-1)))
                    r2=re**2+ro**2/(1+beta)
                    for lam in (1.5,2.,2.5,3.,3.5,4.,5.):
                        x=A+w/rho
                        y=(A+48*w)/lam
                        z=w*np.sqrt(48/(rho*lam))
                        a=(x+y+np.sqrt((x-y)**2+4*z**2))/2
                        b=B+4*rho*2*48**2*g*g*rho*eps/(1-rho)*(a-A)
                        M.append(((r2*a+b/a)*1.e6,k,round(p,2),round(beta,2),lam))
        for lam in (1.5,2.,2.5,3.,3.5,4.,5.): print('dynamic',g,lam,*min(x for x in M if x[-1]==lam)[:-1])
if __name__=='__main__':
    dynamic()
    data=setup(4096)
    for tau in (.97,1.02,1.06,1.09,1.12):
        for pen in (1.,1.5,2.,2.5,3.,3.5,4.,5.):
            if tau/pen<.15:continue
            print('price',tau,pen,*price(data,tau,pen))
