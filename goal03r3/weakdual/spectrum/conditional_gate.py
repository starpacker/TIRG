"""Conditional passive rejection on the original 123-dimensional modes."""
from mpmath import iv
from itertools import product
R=iv.mpf
S=iv.sqrt
def gate(y='5',gamma=240,t='2.2',verbose=True):
    y,g,t=R(y),R(gamma),R(t)
    n=123
    Q=[1+9*sum(i*i for i in x) for x in product(range(-3,4),repeat=3) if sum(i*i for i in x)<=9]
    q=max(Q)
    assert (len(Q),q,sum(Q),sum(i*i for i in Q))==(n,82,6495,408471)
    K4=S(S(R(45)))
    C4=S(S(sum(R(1)/i**2 for i in Q)))
    h=R('.001');s=S(2*h)
    v=h*(S(q*g)+K4*y**3/6)
    u=y+K4*v
    a=q+S(45)*u**2/2
    assert h*a<1
    # Negative gradient energy left after paying the deterministic trapezoid.
    delta=C4*K4*v/S(R(8))
    # Square of the operator norm of the 2D shear (x,y)->(x,y+delta*x).
    lam=1+delta**2/2+delta*S(1+delta**2/4)
    d=(2-h*a)/4-y*K4*v*C4**2/12
    tr=sum(i*i for i in Q)+sum(Q)*y**2+n*u**4/4
    w=t*h*h*a**2
    assert w<1 and d>0 and t*h*a*lam/(4*(1-w))<d
    mgf=t*h*h*tr/(2*(1-w))
    core=iv.exp(mgf)*(t/(1+t))**t/(1+t)
    b=v/h
    rem=S(3*h*h*n**2*y**2+15*s**6*n**3/36)
    dot=g+q*v**2+u**4/6
    r2=S((h*n*dot)**2+2*n*h**2*(K4*b*u)**2+15*s**6*n*n*b*b/36)
    grad=h*(2*r2+2*s*S(tr)*rem+rem**2)/4
    # Cubic trapezoid. Odd terms use half the absolute first moment.
    off=h*(g+y**4/6)
    T1=s**3*S(15)*n*y/24
    T2=s**2*S((n*off)**2+2*n*(K4*y*v)**2)/4
    T3=s*(y*S(n)*K4*v*v)/S(2*iv.pi)/4
    trap=T1+T2+T3
    low=core+grad+trap
    hit=iv.exp((n-g)/2)*(g/n)**(R(n)/2)+iv.exp(R('.3')*y**2-y**4/24)/R('.54')
    assert g>n and y>=4
    if verbose:
        print('gate mgf condition',float(d.a),float((t*h*a*lam/(4*(1-w))).b))
        print('gate body core, nonlinear, trapezoid, total, exception',*[float(x.b) for x in (core,grad,trap,low,hit)])
    return low.b,hit.b
if __name__=='__main__':
    iv.dps=45
    gate()
