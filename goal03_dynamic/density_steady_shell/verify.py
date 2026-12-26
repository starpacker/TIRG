from check import *
from fractions import Fraction as F
from guard import constants
from itertools import product
def verify(c):
    tab=constants()
    assert set(shell)=={15,76} and all(Q[shell]==10)
    assert F('.4087')**2>F(2)/F('11.974')
    assert F('1.414214')**2>2
    p=probe.static(0)[0][:80].copy()
    p[:2]=X()
    p[:,0]=np.clip(p[:,0],-7.80,6.17)
    p[2:12,1:]=0.
    for i,a in enumerate(arm):p[2+i,a]=9.99
    p[12:16,shell]=0
    p[16:19,0]=[-7.80,-.824,6.17]
    p[16:19,1:62]=9.99/np.sqrt(61)
    p[16:19,62:]=0.
    p[19:24,1:]*=9.99/np.linalg.norm(p[19:24,1:],axis=1,keepdims=True)
    assert np.max(np.linalg.norm(p[:,1:],axis=1))<=10
    r=np.array([0.,.125,1.,3.,8.5])
    d=probe.static(1)[0][:len(p)]
    d[:,0]=0.
    d/=np.linalg.norm(d*np.sqrt(q),axis=1,keepdims=True)
    dirs=[d]+[np.tile(np.eye(123)[i]/np.sqrt(q[i]),(len(p),1)) for i in shell]
    results=[]
    g=c.d.fees
    g.restype=None
    g.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p]
    for m,k in product([4,6,8],[2,3,4]):
        tau=.0625
        L,err,box=c.checked(p,r,m,k,tau)
        cen=coeff(p,m,k)*tau
        y=modes(p)
        y[:,0]=0.
        Z=realspace(y,v)
        Y=realspace(y,shell)
        T=p[:,:1]+.824
        B=-(T+realspace(y*Q,v))-(T+Z)**3/6+.02*sum(realspace(y*(3j*u[:,i]),v)**2 for i in range(3))
        pp=(p[:,shell]**2).sum(1)
        t=T[:,0]
        ref=tau/16*((m*(m-1)*t**(m-2)+m*t**(m-1)*B.mean(1))*pp**k
            +t**m*pp**(k-1)*(4*k*k+2*k*(Y*B).mean(1)))
        assert np.all(abs(L-ref)<=err)
        assert np.all(box[:,0,0]<=cen) and np.all(box[:,0,1]>=cen)
        assert np.all(box[:,:,0]<=box[:,:,1])
        lim=np.empty((len(p),len(r),2,129))
        g(c.tab,len(p),p.ctypes.data,len(r),r.ctypes.data,m,k,lim.ctypes.data)
        t=np.arange(129)/16.
        y0=np.r_[t[:-1],t[1:],t[:-1]+.03125,8.,10.,16.]
        poly=np.array([y0,-y0])[:,:,None]**np.arange(11)
        for i,w in enumerate(r):
            for direction in dirs:
                a=coeff(p+w*direction,m,k)
                assert np.all(box[:,i,0]<=tau*a)and np.all(box[:,i,1]>=tau*a)
                tt=np.einsum('pko,bo->bpk',poly,a)
                assert np.all(tt[:,:,:-3].reshape(len(p),2,3,128).max(2)<=lim[:,i,:,:128])
                assert np.all(tt[:,:,-3:]<=lim[:,i,:,128:129]*(y0[-3:]/8)**10)
        results.append(dict(m=m,k=k,med_guard=np.median(err[24:]).item(),max_guard=err[24:].max().item(),
                            max_ratio=(abs(L-ref)/err).max().item()))
    return dict(tables=tab,states=len(p),radii=r.tolist(),directions=len(dirs),status='pass',tested=results)
if __name__=='__main__':
    c=Checks()
    try:result=verify(c)
    finally:c.clean()
    print(json.dumps(result,indent=2))
    if '--write'in sys.argv:
        with (here/'verified.json').open('x')as f:json.dump(result,f,indent=2)
