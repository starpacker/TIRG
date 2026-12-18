from angular import *
from scipy.special import ndtr,betainccinv,betainc
def quick():
    n=1<<23
    p=betainccinv(np.array(L.ranks),n+1-np.array(L.ranks),np.exp(-19.25))
    top,idx,t,s,val=sources()
    R=t[val]
    k,j=np.asarray(options,dtype=float).T
    grid=np.arange(129)/128
    z=np.exp(-(j[:,None]*grid/8)**2)
    G=betainc(k[:,None],65-k[:,None],z)
    H=G[None,:,:]*np.exp(-(R[:,None,None]*grid/s[val,None,None])**2)
    A=-np.diff(H,axis=2,append=0.)
    Q=np.arange(3.,12.,.002)
    M=ndtr(-Q[:,None,None]+R[None,:,None]*grid)
    u=np.einsum('qtx,tkx->qtk',M,A,optimize=True)
    test=np.stack([np.argmax(u<pp,axis=0) for pp in p])
    y=ndtr(-Q[test])
    return y
def base():
    _,_,t,s,_=sources()
    n=512
    p=np.array([float(L.order(n*16384,r)) for r in L.ranks])
    pp=L.tube.guess(p[:,None],t[None,1:]*1.006,t[None,1:]/s[None,1:],0,0,False)
    import recheck
    top,idx,t,s=L.checked(n)
    tab=retest.table(n)
    ext=retest.ceiling(n,top,idx,tab)
    P=recheck.guess(p[:,None],1.006*t[None,1:],t[None,1:]/s[None,1:],64,16)
    for j in range(3):
        yield np.hstack((top[-np.array(L.ranks),j,:],ext[-np.array(L.ranks),j,:])).ravel(),np.hstack((p[:,None],ndtr(pp),p[:,None],ndtr(P))).ravel()
def assess():
    a=load()
    print('estimated improvement only',len(a['keys']),flush=True)
    y=quick()
    val=sources()[-1]
    for j,(v,p) in enumerate(base()):
        def cost(x,p):
            o=np.argsort(x)
            x,p=x[o],p[o]
            d=np.diff(np.maximum(0,np.r_[0,x]**(2 if j<2 else 1)-L.caps[2*j]))
            return d@np.minimum.accumulate(np.r_[1.,p[:-1]])
        x=a['levels'][:,j,val,:]
        print(j,'old',cost(v,p),'new',cost(np.r_[x.ravel(),v],np.r_[y.ravel(),p]))
if __name__=='__main__':assess()
