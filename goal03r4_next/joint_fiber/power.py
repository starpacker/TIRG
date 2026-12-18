"""Screening only. Adds a tail on the equal-drive mixture and its joint passive cost."""
from scout import *
def opt2(k=4,tau=.30,cap='JS'):
    weight=[.000777575453,.0008916096,.00007526458]
    p=np.tanh(np.arange(.02,3.75,.115))
    p=np.r_[0,p,np.tanh(k/2),np.tanh(k/4),.999999]
    pts=np.array(np.meshgrid(p,p,p)).reshape(3,-1)
    def col(t,sign):
        r,y,z=t
        u,v,w=price(t,k,tau,1,sign,cap)
        m=np.maximum(r*odds(r)-3.266*geom(r,y,z,tau,version=0)[0],0)
        return np.stack((u,v,m,w))
    P=np.hstack([col(pts,sign) for sign in (-1,1)])
    P=P[:,P[3]>1e-11]
    H=P/P[3]
    row=np.unique(np.argmin(H[0,:,None]*np.linspace(.45,.98,40)[None,:]+H[1,:,None]+H[2,:,None]*np.linspace(.0001,.3,40)[None,:],axis=0))
    a=H[:,row]
    best=None
    for _ in range(24):
        lp=linprog(weight,-a[:3].T,-a[3],method='highs')
        assert lp.success
        j=np.argmin(lp.x@H[:3])
        if lp.x@H[:3,j]<1-1e-9:
            a=np.column_stack((a,H[:,j]));continue
        worst=1-1e-8
        j=None
        for sign in (-1,1):
            def fn(x):
                t=col(x,sign)
                return t[:3]@lp.x/t[3] if t[3]>1e-10 else 2
            opt=differential_evolution(fn,[(0,1-1e-9)]*3,tol=3e-8,seed=935+_,popsize=6)
            if opt.fun<worst:
                worst=opt.fun
                j=col(opt.x,sign)
                best=np.r_[opt.x,sign]
        if j is None:break
        a=np.column_stack((a,j/j[3]))
    print(k,tau,cap,*lp.x,lp.fun,best,flush=True)
if __name__=='__main__':
    import sys
    for k in [3.5,4.,4.5,5.,5.5,6.]:
        opt2(k,tau=float(sys.argv[1]) if len(sys.argv)>1 else .30)
