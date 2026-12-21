"""Cartesian white Jacobian and explicit two-slot flattening. Deterministic checks only."""
from jet import *
import json
def deterministic():
    i=np.arange(123)
    z=np.zeros((9,123))
    z[1,0]=3.2
    z[2:,0]=np.linspace(-2,2,7)
    for j in range(2,9):z[j,1:]=np.where((i[1:]*79+j*13)%19<j,1,-1)*(.3*j/np.sqrt(np.array(q[1:],float)))
    return z
def check(e,arm):
    cam,_=list(space.angles())[arm]
    zz=deterministic()
    inp=np.arange(123)
    c=np.array(w)
    packed=lambda a:((a[...,0]+10)*23+a[...,1]+10)*23+a[...,2]+10
    lookup=np.full(23**3,123)
    lookup[packed(c)]=inp
    target=c[cam]
    rem=target[:,None,:]-c
    p=lookup[packed(rem)]
    a=lookup[packed(rem[:,:,None,:]-c)]
    hidden=np.ones(124);hidden[cam]=0
    cubic=(hidden[None,None,:123]+hidden[None,:123,None]+hidden[a])>0
    one=(hidden[None,:123]+hidden[p])>0
    K=np.r_[space.Q-1,0.]
    q=K+2.974
    r=1/np.sqrt(q[:123])
    gate=(K[None,:123]+K[p]-K[cam,None])*.01-.412
    hq=(K[None,:123]-K[cam,None])*q[None,:123]
    hq+=(K[p]-K[cam,None])*q[p]
    g=gate-.04*hq/(q[None,:123]+q[p]+q[cam,None])
    errors=[]
    for z,val in zip(zz,e.run(zz,arm)):
        y=(z[1:62]-1j*z[62:])/np.sqrt(2)
        y=np.r_[z[0],y,y.conj(),0.]
        for s,d in enumerate((gate,g)):
            coef=d*one
            # J and H computed directly from ordered cubic derivatives.
            H=(coef[:,:,None]*(p[:,:,None]==inp)-.5*cubic*y[a])*r[:,None]*r
            v=(((inp==cam[:,None])*((.425,.575)[s]+.5*np.sum(hidden[:123]*r*r))
               +2*coef*y[p]-.5*(cubic*y[a]@y[:123]))*r)
            for i,t in enumerate((v,H.reshape(6,-1))):
                gram=t@t.conj().T
                l=np.linalg.eigvalsh(gram)
                floor=max(l[-1],0)**.5
                expected=np.sum(l**32)**(1/64)
                printed=val[s+2*i]-2e-6
                errors.append(abs(printed-expected))
                assert printed+1e-11>=floor and abs(printed-expected)<4e-9
    return len(errors),max(errors)
if __name__=='__main__':
    assert __debug__
    e=Engine((0,1))
    try:
        for arm in range(2):print('AB'[arm],check(e,arm))
    finally:e.clean()
