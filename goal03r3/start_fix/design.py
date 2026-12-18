"""Find a time-dependent certificate by linear programming. No data."""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
def design(n=16,d=5):
    dt=64/n
    k=np.arange(2,d+2)
    t=np.arange(n+1)*dt
    a=2.28*(1-np.exp(-.00268*t))/2.68
    m=.000466-a[:-1]/.16*.000067
    s=(1-a[:-1]/.16)*.000195+(a[:-1]/.16)*.000164
    J=(m-.000261982*(t[:-1]<48)+a[1:]**4*3.37/16000).cumsum()*dt
    B=a[1:]**4*3.37/16000+.000005*35*a[1:]**2*np.sqrt(2*J)
    z=np.arange(1,70)[:,None]/70
    P=z**k
    W=2*k*z**(k-1)*(1-z)*(2*k-1-(2*k+1)*z)
    log=-np.log(1-z)
    ident=np.eye(n*(d+2))
    f=ident[:d*n].reshape(n,d,-1)
    g=np.concatenate([f[1:],np.zeros_like(f[:1])],axis=0)
    b=ident[d*n:d*n+n]
    l=ident[d*n+n:]
    # b, l in 1e-5 and 1e-3 units respectively.
    rows=[np.einsum('k,jki->ji',2*k/(2*k-1),f)]
    rhs=[np.ones(n)]
    obj=np.sum(b+200*J[:,None]*l,axis=0)
    def add(q,eta):
        # Only posterior.py verifies the time-dependent inequality.
        A=1e4*P@(g-f)/dt
        y=1e4*(m[:,None,None]+s[:,None,None]*eta)
        E=A+y*(W@q)-.1*eta**2*b[:,None]-10*log*l[:,None]
        rows.append(E.reshape(-1,len(obj)))
        rhs.append((-y*z).ravel())
    for v in (0.,.5,1,3,6,12,25,50):
        for q in (f,g):add(q,v)
    for _ in range(5):
        out=linprog(obj,A_ub=csr_matrix(np.concatenate(rows)),b_ub=np.concatenate(rhs),bounds=(0,None))
        assert out.success,out.message
        x=out.x
        print('upper predictor',np.sum(B)*dt+out.fun*1e-5*dt)
        for q in (f,g):
            u=z+W@q@x[...,None]
            eta=s[:,None,None]*u/(2e-5*(b@x)[:,None,None])
            add(q,eta)
    return np.column_stack((f@x,b@x,l@x))
if __name__=='__main__':
    import sys
    p=design(*(int(x) for x in sys.argv[1:] if x!='--save'))
    print(p)
    # Only verification of the archived candidate is normative. Retraining
    # is diagnostic and leaves the candidate intact.
    if '--save' in sys.argv:np.savetxt('proposal.csv',p,fmt='%.10f',delimiter=',')
