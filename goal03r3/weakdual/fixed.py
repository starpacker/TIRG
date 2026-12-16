"""Fixed parameters for the new trial's independent tail test. See freeze.md."""
from weakline import *
from scipy.special import ndtri,ndtr,betaincinv
N=2**23
BLOCK=32768
SIZE=N//BLOCK
den=1.273
ranks=np.array([1,2,4,8,16,32,64,128])
order=np.arange(35)
caps=np.array([.0075,.0025])
Lrisk=17
seed=18645071155962381516489765
ts=np.arange(.125,6.001,.125)
ms=np.arange(0,6.01,.125)
grids=np.array([(t,b) for t in ts for b in np.arange(.75,2.876,.125)
                if .20<=t/b<=2.55 and abs(b-(.92+.86*np.sqrt(t)-.08*t))<=.325])
U=np.sum(1/q)**.5
P=np.sum(1/q**2)**.5
L=np.max(((1-a)/h-K-1)/np.sqrt(q))
def evalgrid(co,meta,sn):
    t,b=grids.T
    r=ts[None,:]
    w0,dm,_,s=meta[:,:4].T
    assert min(w0)>1e-300
    dm=dm+1e-8
    s=s+1e-8
    sn=sn+1e-8
    xx2=np.sqrt(24*(sn*.5-np.log(w0)))[:,None]
    A=L+U*xx2/2
    B=U*np.sqrt(P*xx2)/2
    C=U*P/6
    def D(r):return np.sqrt(.0005)*(dm[:,None]+r*(A+r*(B+r*C)))
    W=np.exp(np.minimum(1.5,np.log(w0)[:,None]+s[:,None]*r+r**2/4))/den
    T=0.
    for k in range(8):
        m=D(r*(k+1)/8)
        T=np.maximum(T,np.sqrt(r*r+2*r*np.sqrt(1-(k/8)**2)*m+m*m))
    m=D(r)
    l=.5*m*(m+np.sqrt(m*m+4))
    R=(1+l)*np.exp(m*m/l)
    ix=np.searchsorted(ts,t)
    c=np.sqrt(co)*(1+1e-8)+2e-11*.35**order+1e-20
    # two simultaneous upper envelopes, AR displacement or likelihood transfer
    cx=np.ascontiguousarray(c.transpose(3,0,1,2))
    def bound(z):
        power=z[:,None,None,:]
        y=np.zeros((len(co),2,3,len(t)))
        for k in range(34,-1,-1):
            y*=power
            y+=cx[k,:,:,:,None]
        num=np.max(y,axis=2)**2*W[:,None,ix]
        return np.maximum(0,num*(1+1e-7)+1e-14-caps[None,:,None]*(1-1e-7)/R[:,None,ix])
    return np.column_stack((bound(T[:,ix]/b).reshape(len(co),-1),bound(t[None,:]/b).reshape(len(co),-1),D(ms[None,:])*(1+1e-7)+1e-14))
