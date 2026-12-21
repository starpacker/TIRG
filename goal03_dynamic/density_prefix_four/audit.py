"""Independent float check: norm squared of (Re F)^2 in seven Gaussian chaoses."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from itertools import product
import numpy as np
from pathlib import Path
from math import factorial as fac
import json
here=Path(__file__).resolve().parent
m=np.array([t for t in product(range(-3,4),repeat=3) if sum(x*x for x in t)<=9])
K=9*(m*m).sum(axis=1)
q=K+2.974
v=1/np.sqrt(q)
i=m@np.array([1,32,1024])
I=np.zeros(32000,dtype=int)+123
I[i]=np.arange(123)
j=i[:,None]+i
l=j[:,:,None]+i
def norms(x,reverse):
    k=x@np.array([1,32,1024])
    t=9*(x*x).sum()
    a=.5*v*(1.974-.5*(.824**2+sum(1/q)))*(abs(i)==k)
    b=.5*v[:,None]*v*(-.412-.18*(m@m.T)-.04*reverse*
        (((K-t)*q)[:,None]+(K-t)*q)/(q[:,None]+q+t+2.974))*(abs(j)==k)
    c=-(v[:,None,None]*v[None,:,None]*v)*(abs(l)==k)/12
    u=c.reshape(len(i),-1)
    mass=lambda a:np.square(a).sum()
    ab=a[::-1]@b;bb=b[:,::-1]@b;ac=(a[::-1]@u).reshape(b.shape)
    bc=(b[:,::-1]@u).reshape(c.shape)
    bc2=u@b[::-1,::-1].reshape(-1)
    cc2=u@c[:,::-1,::-1].reshape(u.shape).T
    g3=2*a[:,None,None]*b+12*bc
    g3=(g3+np.moveaxis(g3,0,2)+np.moveaxis(g3,2,0))/3
    g4mass=0.
    # Four-leg total momenta 0,2k,-2k only. Padded last index means an absent mode.
    Q=np.pad(c,((0,1),(0,1),(0,1)))
    for h in range(123):
        for w in [0,2*k,-2*k]:
            J,L=np.nonzero(I[w-i[h]-j]!=123)
            R=I[w-i[h]-j[J,L]]
            val=(a[h]*c[J,L,R]+a[J]*c[h,L,R]+a[L]*c[h,J,R]+a[R]*c[h,J,L])/2
            for r,s,t in [(J,L,R),(L,J,R),(R,J,L)]:
                val+=b[h,r]*b[s,t]/3
                for sign in [-1,1]:
                    p=sign*k-i[h]-i[r]
                    val+=3*Q[h,r,I[p]]*Q[s,t,I[-p]]
            g4mass+=mass(val)
    g0=mass(a)+2*mass(b)+6*mass(c)
    sectors=[g0*g0,mass(4*ab+12*bc2),2*mass(np.outer(a,a)+6*ac+4*bb+18*cc2),
             6*mass(g3),24*g4mass,48*(mass(b)*mass(c)+6*mass(bc)+3*mass(bc2)),
             36*(2*mass(c)**2+18*mass(cc2))]
    return [2*g0,8/3*sum(sectors)]
if __name__=='__main__':
    table=json.loads((here/'checked.json').read_bytes())
    for key,k in zip('acd',[(0,0,1),(0,1,2),(0,1,1)]):
        for r,label in enumerate(('D','D-2U')):
            y=norms(np.array(k),r)
            err=np.array([float(table[key][label][t]) for t in ('energy','fourth')])-y
            print(key,label,*err)
            assert np.max(abs(err-3.1851164657795884e-11))<1e-14
