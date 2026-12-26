import sys,os
for var in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[var]='1'
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/('density_'+x)) for x in ('zero_isoperimetry','steady_stein','replica')]
import experiment,probe
import numpy as np
from core import q,angles,modes,realspace,u,Q,v,Engine
arm=list(angles())[0][0]
shell=arm[[0,3]]
def raw(z):
    y=modes(z)
    y[:,0]=0
    Z=realspace(y,v)
    Y=realspace(y,shell)
    Zk=realspace(y*Q,v)
    G=sum(realspace(y*(3j*u[:,i]),v)**2 for i in range(3))
    B=.02*G-Z**3/6
    return (np.sum(z[:,shell]**2,1),np.sum(z[:,1:]**2,1),B.mean(1),
            (Y*Z**2).mean(1),(Y*B).mean(1))
def coeff(z,m,k):
    p,s,U,d,e=raw(z)
    a=p**k
    b=p**(k-1)
    c=np.zeros((len(p),11))
    c[:,m-2:m+3]=np.column_stack([m*(m-1)*a,m*U*a,
      (4*k*k+2*k*e)*b-(20*k+m*(1+s/2))*a,-k*d*b,-(m/6+k)*a])/16
    return c
def X():
    return np.array([experiment.scan(i)[j]for i,j in [(102,683),(339,41)]])
if __name__=='__main__':
    x=X()
    print(shell,q[shell],raw(x))
    t=np.arange(1.6,4.51,.1)
    k=Engine()
    z=np.tile(x,(len(t),1));z[:,0]=np.repeat(t,2)-.824
    fees=np.zeros((2,len(t),2))
    try:
        l,p=probe.physical(x,.03125)
        qv=k.run(z).reshape(len(t),2,-1)
        w=qv[:,:,0].T
        for i in [0,1]:
            vv=(qv[:,:,1+6*i:7+6*i]**2).sum(axis=2).T**2
            H=vv+np.einsum('ij,tj->it',l,t[:,None]**np.arange(11))+160*(w-np.log(16))
            print(i,'max',H.max(axis=1),'t',t[H.argmax(axis=1)])
            for m in [4,6,8]:
                for n in [2,3,4]:
                    ff=np.einsum('ij,tj->it',coeff(x,m,n),t[:,None]**np.arange(11))
                    print(m,n,(-H/ff).max(axis=1), (H+.05*ff).max(1),t[(H+.05*ff).argmax(1)])
    finally:k.clean()
