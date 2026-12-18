"""Cellwise deterministic Gram bounds. Inputs are fixed, not a stationary cubature."""
from matrix import *
from scipy.special import ndtri

def phi(t):return np.exp(-np.asarray(t)**2/2)/np.sqrt(2*np.pi)
def shell(p):
    if p<=0:return 0.
    if p>=1:return 1.
    t=-ndtri(p/2)
    return p+2*t*phi(t)
def peak2(A,B):return peak(sy(B@A@B.T))
def step(A):return sy(A+A.T)
def fourcorners(z,ell):return np.array([[a,b] for a in z for b in ell])
def gate(o):
    a=o.a;beta=o.beta;mu=o.muD
    R=o.rlo;S=o.rhi
    sd=np.hypot(a,beta)
    p0=max(R,mu**2/(mu**2+sd**2) if mu>0 else 0.)
    p1=min(1,sd**2/(mu**2+sd**2) if mu<0 else 1.)
    eu=root(o.u@o.hfl@o.u)+o.h6
    d=root(o.u@sq(o.D2)@o.u+eu*eu)
    if a>1e-13:
        dx=np.sqrt(7/12)*d/a+phi(1)*beta**2/(2*a*a)
        pc=ndtr(mu/a)
        p0=max(p0,pc-dx)
        p1=min(p1,pc+dx)
    z=[max(0,p0-S),p1-R]
    ell=[-phi(0),phi(0)]
    # Lower E D_+ via half-spaces, then lower E[1_{D>0} L].
    e=max(0,mu,R)
    if o.herm is not None:
        t=np.linspace(-6,8,281)
        H=[t,t*t-1,t*(t*t-3)]
        lower=ndtr(-t)*o.mu0+phi(t)*(o.d0+sum(c*y for c,y in zip(o.herm,H)))
        e=max(e,lower.max())
    # Optimize a linear functional over the (chi,H_chi) Bessel disk.
    pbar=np.clip(.5,p0,p1)
    radius=root(pbar*(1-pbar))
    nmin=e-max(mu*p0,mu*p1)
    if nmin>0 and a>1.e-13:
        assert nmin<=sd*radius+1e-12
        ell[0]=(a*nmin-beta*root((sd*radius)**2-nmin**2))/(sd*sd)
    lmax=phi(ndtri(pbar))
    if a>1.e-13:
        t0=-mu/a
        floor=phi(t0)+min(t0*(p0-pc),t0*(p1-pc))-(phi(0)*beta**2/2+beta*d)/a**2
        ell[0]=max(ell[0],floor)
    # By Gaussian integration by parts, E[(1-alpha)L]=E[M D_u].
    ell=[max(-lmax,ell[0])-a*z[1]-d/2,lmax-a*z[0]+d/2]
    ell=np.clip(ell,-phi(0),phi(0))
    zbar=np.clip(.5,*z)
    emid=np.clip(0,*ell)
    w=root(zbar*(1-zbar)-emid**2)
    assert p0<=p1 and ell[0]<=ell[1] and 0<=z[0]<=z[1]<=1
    return z,ell,w,p0,p1,d,e

def radial(o,power=0.,length=1,rate=1.):
    # P(x)=sum_l (A_l x)^⊗2, A_l diagonal, restricted to hidden coordinates
    q=o.q
    W=o.W
    d=1-h*q
    A=(h/2*q*q*(d*d-1))*(q/82)**power
    x,y=o.to(o.x),o.to(o.m0)
    R=np.zeros_like(o.K)
    for j in range(length):
        R+=(1-o.rhi)*sq(o.E.T@(A*x))-sq(W.T@(A*y))-s*s*sq(A[:,None]*W)
        A*=d*d*np.sqrt(rate)
    return sy(R)
def drift(o,z,power=0.,margin=.002):
    W=o.W
    A=(h/2*o.q**2*((1-h*o.q)**2-1))*(o.q/82)**power
    y=o.E.T@(A*o.to(o.x))
    v=W.T@(A*o.to(o.m0))
    L=s*A[:,None]*W
    d=L.T@o.c
    S=major([sq(o.D2)+o.hfl,o.h6**2*o.eye])
    return [sy(sq(y)-(1+margin)*sq(v)+zi*step(np.outer(v,d))-
            (sq(L)+L.T@S@L/(4*margin*(1-o.rhi)))/(1-o.rhi))
            for zi in [z[0]/(1-o.rlo),z[1]/(1-o.rhi)]]
def compare(o,eta=.09,mt=.9,amt=.04,details=None):
    z,ell,w,p0,p1,d,e=gate(o)
    corners=fourcorners(z,ell)
    mu,Y,G2,G3,hi=o.gram(o.W)
    B0=major([G2+G3]+hi,o.Ki)
    P=o.Pv
    # Acceptance envelope. Restricted second moments of a Gaussian linear form.
    lam=1. if o.a<1.e-13 else min(1,np.sqrt(2)*np.hypot(d,root(peak(sq(o.D2)))+root(peak(o.hfl))+o.h6)/o.a)
    acc=lambda z0,b0: sq(P)+z0*sq(mu)+b0*step(np.outer(mu,o.u@(Y-P))) \
        +lam*w*(mt*sq(mu)+sq(Y-P)/mt) \
        +shell(z[1])*(sq(Y)+sq(Y-2*P))*.5
    eacc=[(1+eta)*acc(zi,ei)+(1+1/eta)*B0 for zi,ei in corners]
    # Direct universal alternate, one binary gate
    gm=sq(mu)+sq(Y)+B0
    a0=sq(P-Y/2)+(sq(mu)+B0)/4
    ealt=(1+mt)*a0+(1+1/mt)*gm/4
    # Rejected atom carries the full J.
    nu,Z,H2,H3,lo=o.gram(o.J0)
    BJ=major([H2+H3]+lo,o.Ki)
    if o.a>1.e-13:
        BT=o.tangent(Z,H2,H3,lo)[0]
    else:
        BT=major([sq(Z)+H2+H3]+lo,o.Ki)
    # Either use tangent flow or the raw perpendicular first chaos.
    raw=sy(BJ+sq(Z)-sq(o.u@Z))
    if peak2(raw,o.Ch)<peak2(BT,o.Ch):BT=raw
    atom=[(1+amt)*sq(zi*nu+ei*(o.u@Z))/o.rlo+(1+1/amt)*w*w*BT/o.rlo for zi,ei in corners]
    if np.ptp(o.x)==0:atom=[np.diag([A[0,0]]+[0.]*(len(A)-1)) for A in atom]
    if np.all(o.x==0):atom=[0*a for a in atom]
    if details is not None:
        acc00=(root(a0[0,0])+root(gm[0,0])/2)**2
        atom00=(max(abs(zi*nu[0]+ei*(o.u@Z)[0]) for zi,ei in corners)+w*root(BT[0,0]))**2/o.rlo
        if np.all(o.x==0):atom00=0.
        details.update(acc00=acc00,atom00=atom00)
    return (z,ell,w,p0,p1,d,e),eacc,ealt,atom
def bound(o,group):
    return max(peak2(g,o.Ch) for g in group)/(1-o.rhi)
def price(o,acc,alt,atom,drift=None):
    if drift is None:drift=np.zeros_like(o.K)
    return min(bound(o,[A+B-drift for A,B in zip(acc,atom)]),bound(o,[alt+B-drift for B in atom]))
def cost(o,acc,alt,atom,R,t):
    H=[(B/(1-o.rhi)-t*d) for d in R for B in atom]
    def val(A):
        return max(peak2(u/(1-o.rhi)+v,o.Ch) for u,v in zip(A*len(R),H))
    return min(val(acc),val([alt]*len(atom)))
def print_table():
    o=Basis()
    for name,x,_ in cases(o)[:9]:
        o.prepare(x)
        for arm in 'AB':
            o.camera(arm)
            details={}
            (z,ell,w,p0,p1,d,e),acc,alt,atom=compare(o,details=details)
            if arm=='A':
                print(name,'rlo rhi p0 p1 z0 z1 e0 e1 w d',*['%.6g'%a for a in [o.rlo,o.rhi,p0,p1,*z,*ell,w,d]],flush=True)
            D=drift(o,z)
            f=lambda t:cost(o,acc,alt,atom,D,t)
            print(arm,'acc alt atom full r25 r40 r60',*['%.6g'%v for v in [bound(o,acc),bound(o,[alt]),bound(o,atom),f(0),f(25),f(40),f(60)]],flush=True)
            a=details['acc00'];b=details['atom00']
            v=(a+b)/((1-o.rhi)*o.K[0,0])
            sel=np.flatnonzero(o.q[~o.vis_idx]>=46)
            H=np.eye(len(o.K))[sel]
            inherited=o.Ch
            o.Ch=solve_triangular(cholesky(H@o.K@H.T,lower=True),H,lower=True)
            print(arm,'acc00 atom00 c00 high0 high60',*['%.6g'%q for q in [a,b,v,f(0),f(60)]])
            o.Ch=inherited
if __name__=='__main__':print_table()
