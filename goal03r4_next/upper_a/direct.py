from bracket import *
def direct(data,tau=1.,pen=1.75,D=.115,b=.10,k=480,n=200,T=1.3):
    W,A,m,v,o,w,j=[v[:,None] for v in data]
    eta=np.exp(-.00096*k)
    x=np.linspace(-1.,1.,n+1)
    best=-np.inf;ae=at=0
    for e in np.linspace(.07,T,n+1):
        y=e*x
        C=e-1-np.log(e)+fx(x)
        val=C+tau*(1-1/pen)/A*(y-o)**2
        for s in (-1,1):
            r=A*(1+s*m);u=e*(1+s*x)/r
            dx=u-(v+s*o)/r
            b0=np.maximum(b,u**2/eta)
            G=np.maximum(0,2*np.sqrt(eta/b0)-u/b0-(w+s*j)/r)**2
            # exact dual G at eta/u with b chosen
            yi=eta/np.maximum(1e-12,u)
            bb=np.maximum(b,yi**2/eta)
            H=np.maximum(0,2*np.sqrt(eta/bb)-yi/bb-(v+s*o)/r)**2
            val-=r/2*(tau*dx**2+D*(G-H))
        M=val.max(axis=1); I=x[val.argmax(axis=1)]
        ae=np.where(M>best,e,ae);at=np.where(M>best,I,at);best=np.maximum(best,M)
    return best,ae,at
if __name__=='__main__':
    u=setup(4096)
    inds=[376,1874,1366,2754,2525,1022,2023,3163,2508,389,418]
    data=[y[inds] for y in u]
    for i,idx in enumerate(inds):print(idx, *(round(y[i],4) for y in data))
    for pen in (1.,1.5,2.,2.5,3.):
        for D in (.10,.17,.24):
            print(pen,D,np.round(direct(data,1.,pen,D,b=.075),4))
