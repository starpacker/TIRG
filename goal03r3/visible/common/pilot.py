"""Static design only, independent engineering centers."""
import sys
from pathlib import Path
parent=Path(__file__).resolve().parents[1]/'ashen'
sys.path.insert(0,str(parent))
from gear import *
from static import intervals, fx
def pair2(data,k=27):
    W,R,X,G,phi,phi2,der,c0,z,d=data
    a=2.28/2.68*(1-.99732**k)
    def one(s):
        b=a*s
        A=np.exp(-b*(G+b*((1+R/2)/2+b*(X/6+b/24))))
        u=s*(phi+b*(der+c0*b*(3*X+b)))
        p=phi2+b*(2*X+b)*d
        w=1+.5*(u*u-z)+(u**4-6*z*u*u+3*z*z)/24+p
        t=u+u*(u*u-3*z)/6
        return A,A*(w+t),A*np.maximum(0,w-t)
    rp,p,h=one(1)
    rm,m,j=one(-1)
    return W,(rp+rm)/2,(rp-rm)/(rp+rm),(p+m)/2,(p-m)/2,(h+j)/2,(h-j)/2
def mid(data,h,x0):
    W,A,m,v,o,r,u=data
    beta,zeta=.007,.034
    a=(x0-1-np.log(x0))/(x0-1)**2
    x=np.clip(o/np.maximum(v,.001),-.99,.99)
    f=fx(x)
    fp=(beta+2*zeta*x*x/(1-.4*x*x))*2*abs(x)/(1-.4*x*x)**2
    hh=(fx(1)-f-fp*(1-abs(x)))/(1-abs(x))**2
    k=h/np.maximum(1e-8,1-m*m)
    s=h-a+k*(x-m)**2
    c=abs(k*(x-m))
    d=k-hh/x0**2
    det=s*d-c*c
    p1=a*abs(v-1)
    p2=fp/(2*x0)
    pay=a*(v-1)**2+f+(d*p1*p1+2*c*p1*p2+s*p2*p2)/np.maximum(det,1e-10)
    ok=(s>.000001)&(d>.000001)&(det>.000001)&(v>.01)&(abs(x)<.98)&(abs(m)<.98)
    fallback=np.where(h>a+.0001,a*(v-1)**2*h/np.maximum(h-a,1e-10)+fx(1),np.inf)
    v1=np.maximum(v,.2)
    z0=x0/v1
    a=np.where(abs(z0-1)>.01,(z0-1-np.log(z0))/np.maximum((z0-1)**2,1e-10)/v1**2,.5/np.minimum(x0,v1)**2)
    s=h-a+k*(x-m)**2
    det=s*d-c*c
    p1=abs(1-1/v1)/2
    alt=v1-1-np.log(v1)+f+(d*p1*p1+2*c*p1*p2+s*p2*p2)/np.maximum(det,1e-10)
    v0=np.where(ok,np.minimum(pay,fallback),fallback)
    return np.where((s>.0001)&(d>.0001)&(det>.0001)&(abs(x)<.98)&(v>.2)&(abs(m)<.98),np.minimum(v0,alt),v0)
def small(data,a,b,k,tau,L,T,x0=.79,n=200):
    W,A,m,v,o,w,opp=[u[:,None] for u in data]
    eta=np.exp(-.00096*k)
    R0=2*np.sqrt(b*eta)*A-b*w
    grid=np.linspace(0,x0,n+1)
    lo=grid[:-1];hi=grid[1:]
    la=1/np.expm1(L)
    aa=1+la
    vv=np.sqrt(1+2*la+la*la*np.cosh(T)**2)-la*np.cosh(T)
    u=((-vv*np.sqrt(lo)+np.sqrt(vv*vv*lo+4*la*aa))/(2*la))**2
    u=np.maximum(u,hi)
    def price(x):
        h0=-np.log(np.maximum(1e-200,x))+x-1
        h1=-np.log(u)+2*np.log(aa/(la+vv*np.sqrt(x/u)))+(u-x)*la/aa+x-1
        cost=(tau*np.maximum(0,v-x)**2+a*np.maximum(0,R0-x)**2)/A
        return h0-cost,h1-cost
    a0,a1=price(lo)
    b0,b1=price(hi)
    C=np.minimum(np.maximum(a0,b0),np.maximum(a1,b1))+(tau+a)*(x0/n)**2/(4*A)
    P=0.
    c=(tau-a*b*b)/(A*(1-m*m))
    d0=.5*a/(A*(1+abs(m)))
    d=np.where(R0>=hi,d0,np.where(R0>=hi-.08,.5*d0,0.))
    P-=np.where(R0>=hi-.08,d0*(1+abs(m))**2*np.maximum(0,hi-R0)**2,0)
    i=o-m*v
    j=-b*(opp-m*w)
    kk=c+d
    l=(i*c+j*d)/kk
    P+=c*d/kk*(i-j)**2
    z=np.maximum(abs(l+m*lo),abs(l+m*hi))
    c=kk
    def upper(F,F0):
        y=c*lo**2-F
        x=c*lo*z
        t=np.where(y>x,x/np.maximum(y,1e-20),1.)
        return F0+F*t*t-c*np.maximum(lo*t-z,0)**2
    z1=fx(.50);F=(fx(1.)-z1)/.75
    val=C-P+np.maximum(upper(z1/.25,0),upper(F,fx(1.)-F))
    j=np.argmax(val,axis=1)
    return np.max(val,axis=1),lo[j]
def split(data,a,b,k,tau,L=1.29,T=1.68,x0=.79,n=200):
    W,A,m,v,o,w,u=data
    m1=mid(data,(tau-a*b*b)/A,x0)
    m2,x=small(data,a,b,k,tau,L,T,x0,n)
    val=W*np.maximum(m1,m2)
    return val,m1*W,m2*W,x
def setup(n=4096):
    guard,fn=prepare()
    rng=np.random.default_rng(663219)
    out=[pair2(fn(field(rng,512))) for _ in range(n//512)]
    return [np.concatenate(x) for x in zip(*out)]
def report(data,p,detail=False):
    out=[]
    for j in range(0,len(data[0]),256):
        out.append(split([x[j:j+256] for x in data],*p))
    val,m,s,x=[np.concatenate(v) for v in zip(*out)]
    print(*p,'combined,mid,pay,peak,x,count',round(val.mean()*1e6/1.273),round(m.mean()*1e6/1.273),round(val.mean()*1e6/1.273+p[3]*381),round(val.max(),6),round(x[val.argmax()],6),sum(m<s),flush=True)
    if detail:
        i=val.argmax()
        print('worst',*(round(y[i],5) for y in data),m[i],s[i])
if __name__=='__main__':
    data=setup()
    for a,b in [(4,.17),(6,.15),(3,.20),(5,.145)]:
        for tau in [.95,1,1.05,1.1]:
            report(data,(a,b,480,tau),True)
