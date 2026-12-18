"""Predictable Gaussian skew fields. Local deterministic matrix checks only."""
from pathlib import Path
import sys,os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'velocity'))
from control import *
def axis(o):
    A=h/2*o.q**2*((1-h*o.q)**2-1)
    return A,o.E.T@(A*o.to(o.x))
def setting(o,mode=1,tau=.04):
    mu,Y,G2,G3,hi=o.gram(o.W)
    c=o.c*(1-o.vis_idx)
    a=np.linalg.norm(c)
    u=c/a if a else o.eye[:,0]
    z=Y*(1-o.vis_idx[:,None])
    Z=(z-np.outer(u,u@z))*a*(mode/max(a,tau)**2)
    # o.tangent will use o.act on the most recent call to gram
    u0,a0=o.u,o.a
    try:
        o.u=u;o.a=1.
        BT=o.tangent(Z,G2,G3,hi)[0]
    finally:
        o.u=u0;o.a=a0
    return u,Z,mu,Y-a*Z,BT
def innergram(o,mode=1,amt=.45,tau=.04):
    e,Z,m,Y,BT=setting(o,mode,tau)
    P=o.Pv
    gm=sq(m)+sq(Y)+BT
    a0=sq(P-Y/2)+(sq(m)+BT)/4
    alt=[(1+t)*a0+(1+1/t)*gm/4 for t in (.5,1.,2.)]
    z,ell,w,*_=gate(o)
    nu,U,H2,H3,hi=o.gram(o.J0)
    if o.a>1e-13:A=o.tangent(U,H2,H3,hi)[0]
    else:A=major([sq(U)+H2+H3]+hi,o.Ki)
    if np.all(o.x==0):A*=0.
    atom=[(1+amt)*sq(zi*nu+ei*(o.u@U))/o.rlo+(1+1/amt)*w*w*A/o.rlo for zi,ei in fourcorners(z,ell)]
    if np.ptp(o.x)==0:atom=[np.diag([r[0,0]]+[0.]*(len(r)-1)) for r in atom]
    return e,Z,alt,atom
def radialrow(o,e,Z):
    A,y=axis(o)
    a=A*o.to(o.m0);W=o.W
    v=a@W
    L=s*(A[:,None]*W-(a@e)*Z+np.outer(e,a@Z))
    # centered second chaos, Gram computed exactly
    ae=A*e
    J=s**4*sy(Z.T@(np.diag(A*A)+(ae@ae)*o.eye-2*(e@ae)*np.diag(A)+2*sq(ae))@Z)
    return y,v,L,J
def directional(o,mode=1):
    e,Z,alt,atom=innergram(o,mode)
    y,v,L,J=radialrow(o,e,Z)
    q=o.q[~o.vis_idx]
    parts=[np.eye(len(y)),np.diag((.03+.97*(q/82)**2)**(-.5))]
    test=[0,10,30]
    def cost(t,C):
        return min(max(peak2(A+B-t*sq(y),C) for B in atom) for A in alt)
    D=.14
    def contraction(C):
        return peak2(sq(o.W)+2*s*s*sq(Z),C)
    return [*(cost(t,G) for G in parts for t in test),
       min(A[0,0] for A in alt),max(B[0,0] for B in atom),
       peak(sq(L)+J),np.trace(sq(L)+J),
       peak(2*s*s*sq(Z)),contraction(parts[0])]
def main():
    o=Basis()
    print('fixed, mode, residual raw and weighted at slopes 0/10/30, zero acc/atom, radial var op/trace, skew and total')
    for name,x,_ in cases(o)[:9]:
        o.prepare(x);o.camera('A')
        for mode in (0,1):
            row=directional(o,mode)
            print(name,mode,*map(lambda v:f'{v:.7g}',row),flush=True)
if __name__=='__main__':main()
