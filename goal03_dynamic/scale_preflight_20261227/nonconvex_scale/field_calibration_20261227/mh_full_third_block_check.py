"""Deterministic true R3 transition ratio on all internal third blocks.
Holds are retained as self-loops; no path simulation."""
import numpy as np
from itertools import product
from mh_local_affine_check import state,idx,logk,K,g
# Physical accepted sequence at steps 0,1,3,4,6,7 is grouped into hold blocks.
# Repeated physical states have same entire field, including third coordinate.
fields=[state(.8+.1*j,.13+j*.44) for j in range(6)]
schedule=[0,1,1,2,3,3,4,5]
for wave3 in [(1,2,0),(2,1,0)]:
    ip=idx[wave3];im=idx[tuple(-np.array(wave3))];z0=idx[(0,0,0)]
    d=2*(len(fields)-2)
    expected=np.repeat([g*K[ip]*(fields[j+1][z0]-fields[j-1][z0]).real for j in range(1,len(fields)-1)],2)
    def likelihood(z):
        fs=[u.copy() for u in fields]
        for j in range(1,len(fs)-1):
            u,v=z[2*j-2:2*j]
            fs[j][ip]=(u+1j*v)/np.sqrt(2);fs[j][im]=np.conj(fs[j][ip])
        allf=[fs[i]for i in schedule]
        # Rejected atom ratio = r_g(x)/r_g(x)=1; accepted edges use full gate.
        return sum(logk(x,y)-logk(y,x) for i,(x,y) in enumerate(zip(allf,allf[1:])) if schedule[i]!=schedule[i+1])
    center=np.array([.02*np.sin(i+.3) for i in range(d)]);eps=.03
    f0=likelihood(center);H=np.zeros((d,d));eye=np.eye(d)
    for i in range(d):
        V=eye[i]*eps
        H[i,i]=(likelihood(center+V)+likelihood(center-V)-2*f0)/eps**2
        for j in range(i):
            W=eye[j]*eps
            H[i,j]=H[j,i]=(likelihood(center+V+W)-likelihood(center+V-W)-likelihood(center-V+W)+likelihood(center-V-W))/(4*eps*eps)
    err=np.linalg.norm(H-np.diag(expected),ord=np.inf)
    print(wave3,'expected diagonal',expected,'max row error',err,'max offdiag',max(abs((H-np.diag(H.diagonal())).ravel())))
    assert err<1e-8
