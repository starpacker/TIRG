"""Solve for two affine right-hand sides. Floating proposals never define a bound."""
from data import *
from time import monotonic
def system(work,space):
    from scipy.sparse import coo_matrix
    from scipy.linalg import cho_solve
    from scipy.linalg.lapack import dpotrf
    from scipy.sparse.linalg import LinearOperator,cg
    sys.path.insert(0,str(home.parent/'density_outer'))
    import signed as s
    mat=s.matrix(space)
    M=np.empty(mat.shape,dtype='d',order='F')
    for off in range(0,7959,64):M[off:off+64]=mat[off:off+64]
    del mat
    M/=P
    C,ok=dpotrf(M,lower=1,clean=0,overwrite_a=True)
    assert ok==0 and np.shares_memory(C,M)
    def solve(v):return cho_solve((C,True),v,check_finite=False)
    entry=setting(work)
    E=edges(work)
    A=coo_matrix((E['f2']/P,(E['f0'],E['f1'])),shape=(len(entry),7959)).tocsr()
    c=np.array(base.reference()[0],float)/(P*D*D)
    dd=entry[:,0]/500
    rt=np.sqrt(abs(dd))
    s0=entry[:,1]/Y
    dp=dd+float(alpha)*np.where(dd>0,144+dd,0)
    wt=dp/rt
    metric=dp/abs(dd)
    a=float(k/d)
    q=metric+a*wt**2
    H=LinearOperator((len(q),len(q)),matvec=lambda x:A@solve(A.T@x)+q*x,dtype='d')
    pre=LinearOperator(H.shape,matvec=lambda x:x/(q+np.where(dd<0,1.001,.01)),dtype='d')
    def go(v):
        cnt=[];st=monotonic()
        x,ok=cg(H,v,M=pre,atol=1e-12,rtol=1e-8,maxiter=45,callback=lambda _:cnt.append(1))
        print('CG',ok,len(cnt),np.linalg.norm(H@x-v),round(monotonic()-st,2),flush=True)
        return x
    u=solve(c)
    z=s0+A@u
    w=go(z)
    raw=float(base.B0['raw'])
    top=raw+c@u-z@w
    assert top>0
    print('base',top,'radius',np.sqrt(top/(4*float(k*d))),flush=True)
    def propose(cam,dr):
        if cam=='null':
            y=-w
            x=solve(c+A.T@y)
            return np.r_[np.rint(y*D),np.rint(x*10**18),D].astype('<i8')
        center,r7,rest,src=target(work,cam,dr)
        g=src[:,0]/FG
        rhs=-a*wt*g
        w1=go(rhs)
        r=float(r7+rest)
        bot=a*(g@g+r)-rhs@w1
        tau=np.sqrt(top/bot)
        y=-w-tau*w1
        incoming=c+A.T@y
        x=solve(incoming)
        direct=(raw+2*s0@y+metric@(y*y)+incoming@x)/(4*float(k)*tau)
        err=tau*((g-y*wt/tau)@(g-y*wt/tau)+r)/(4*float(d))
        print(cam,dr,'t',tau,'center',float(center),'band',direct,'rest',err,'fourth',float(center)+direct+err,
              'mid',float(center)-z@w1/(2*float(k)),flush=True)
        vec=np.r_[np.rint(y*D),np.rint(x*10**18),np.rint(tau*D)]
        assert np.max(abs(vec))<9*10**18
        return vec.astype('<i8')
    return propose
if __name__=='__main__':
    w,space=map(Path,sys.argv[1:3])
    fn=system(w,space)
    for c,dr in [*records(),('null','')]:
        if c not in sys.argv[3]and c!='null':continue
        t=fn(c,dr)
        if '--save'in sys.argv:
            with (w/(c+dr+'.gz')).open('xb')as f:f.write(gzip.compress(t.tobytes(),mtime=0))
