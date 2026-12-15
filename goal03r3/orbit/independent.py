"""Independent checks of orbit geometry, 4096 sign average, and entropy."""
from itertools import product
from math import log
import static as st
from kernel import prepare, np, wave, K


def check():
    triads=[(i,j,k) for i in np.flatnonzero(K==9) for j in np.flatnonzero(K==18)
            for k in np.flatnonzero(K==45) if not any(wave[i]+wave[j]+wave[k])]
    assert len(triads)==24 and len(set(k for i,j,k in triads))==24
    # Real conjugate pairs, one fixed nonsymmetric deterministic point.
    high=np.where((K==45)&(np.arange(123)<61))[0]
    assert len(high)==12
    def field(r):
        a=np.arange(61)
        low=np.sin(a*r)+1j*np.cos(a*r*r)
        return np.r_[low,.41,low[::-1].conj()]/np.sqrt(K+1.6)
    x,y=field(.923),field(1.125)
    out=[]
    for sign in np.array(list(product([1,-1],repeat=12))).reshape(-1,64,12):
        w=np.ones((64,123))
        w[:,high]=w[:,122-high]=sign
        a=x*w
        grid=st.space(a)
        grad=st.spec(grid**3)/6
        f=.01*(2*st.spec(grid*st.space(K*a))[:,st.ix]-K*st.spec(grid*grid)[:,st.ix])
        out.append(np.stack((w*grad[:,st.ix],w*f),axis=1))
    proj,force=np.vstack(out).mean(0)
    f,U,G,W,J=st.action(x[None,:])
    assert abs(np.vdot(x,proj)/4-W[0])<1e-12
    assert np.max(abs(st.Q*x+proj-J[0]))<1e-12
    def clip(v):
        return v/max(1,np.linalg.norm(v)/2)
    F=.01*(2*st.spec(f*st.space((K*x)[None,:]))[:,st.ix]-K*st.spec(f*f)[:,st.ix])
    F=F[0]-force[61]*np.eye(123)[61]
    force[61]=0
    F-=clip(force)
    d=proj-1.67*x
    v=clip(d)+(K+2.67)*x-G[0]
    e=(np.vdot(F,F).real+np.vdot(v,v).real)/4000
    o=np.vdot(F,v).real/2000
    cleanup,calc=prepare()
    try:
        src=np.repeat(x[None,:],8,axis=0)
        dst=np.repeat(y[None,:],8,axis=0)
        z=calc(src,dst)[0]
        assert abs(z[2]-e)<1e-12 and abs(z[3]-o)<1e-12
        print('orbit count, sign averages, deterministic drift prices',len(triads),len(np.vstack(out)),e,o)
        def logratio(x,y):
            _,u,g,w,l=st.action(x)
            _,v,q,z,m=st.action(y)
            def lr(u,v,g,q):
                h=st.h
                return (u-v+st.dot(x-y,(x+y)*st.Q)/2
                        +(st.norm(y-x+h*g)-st.norm(x-y+h*q))/(4*h))
            return lr(u,v,g,q),lr(w,z,l,m)
        alt=np.array(logratio(src,dst))[:,0]
        assert abs(z[-2:]-alt).max()<1e-10
        print('direct log gate discrepancy',abs(z[-2:]-alt).max())
    finally:
        cleanup()


def bits():
    # Perfectly shared underlying orientation, independent fair random flips.
    for eta in [0.,.6,1.]:
        odd=((1+eta)*log(1+eta)+((1-eta)*log(1-eta) if eta<1 else 0))/2
        p=np.zeros(4096)
        p[0]=(1+eta)/2
        p[-1]=(1-eta)/2
        total=sum(a*log(a*4096) for a in p if a)
        assert 12*odd<=total+1e-12
        print('12 identical orientation bits, JS sum, full orbit KL',12*odd,total)
    print('unconstrained hidden reference concentrated on identical signs would instead give',log(2))

if __name__=='__main__':
    check()
    bits()
