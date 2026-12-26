"""Independent 16-grid real FFT evaluation of original 123-mode defect, exact no alias."""
import numpy as np
from scipy.fft import rfftn,irfftn
from mass_tangent import K,q,keys,G,defect as old
P=16;N=len(q);pos=np.flatnonzero(keys[:,2]>=0);neg=np.flatnonzero(keys[:,2]<0)
coord=tuple((keys[pos]%P)[:,d]for d in range(3))
def fields16(X):
    gr=np.zeros((*X.shape[:-1],P,P,P//2+1),complex)
    gr[...,coord[0],coord[1],coord[2]]=X[...,pos]
    return irfftn(gr,s=(P,P,P),axes=(-3,-2,-1))*P**3
def modes16(X):
    a=rfftn(X,axes=(-3,-2,-1))/P**3
    v=np.empty((*X.shape[:-3],N),complex)
    v[...,pos]=a[...,coord[0],coord[1],coord[2]]
    v[...,neg]=v[...,N-1-neg].conj()
    return v
def fast(X,H,rho=0.):
    a,b,c,d=fields16(np.stack([X,X*K,H,H*K],axis=0))
    aa,ab,aaa,ac,bc,aba=modes16(np.stack([a*a,a*b,a*a*a,a*c,b*c+a*d,a*a*c],axis=0))
    D=(q-1-rho-K)*X+G*(ab-.5*K*aa)-aaa/6
    DH=(q-1-rho-K)*H-X+G*(bc-K*ac)-.5*aba
    return D,DH
if __name__=='__main__':
    import time,json
    from mass_tangent import realnoise
    rng=np.random.default_rng(202612270527);X=np.repeat((realnoise(rng,8)/np.sqrt(q))[None],3,axis=0);H=X*.4
    X[0,:,61]+=.824;X[1,:,61]-=.824
    r,s=old(X,H);u,v=fast(X,H);err=max(np.max(abs(r-u)),np.max(abs(s-v)))
    assert err<1e-10
    times=[]
    for fn in (old,fast):
        st=time.time()
        for _ in range(40):fn(X,H)
        times.append((time.time()-st)/40)
    out={'scope':'same original Fourier drift and tangent, independent dealiased real FFT implementation','max_error':float(err),'per_call_seconds':times,'speedup':times[0]/times[1]}
    print(json.dumps(out));open('fast_defect.json','w').write(json.dumps(out,indent=2)+'\n')
