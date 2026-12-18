"""Harmonic overlap, using a common centered Gaussian in the accepted branch."""
from passive import R,S,h,n,s,q,Q,J,C4,offset,iv

def harmonic(y='5.3',gamma=260,show=False):
    y,g=R(y),R(gamma)
    assert y>=4 and g>n
    hit=iv.exp((n-g)/2)*(g/n)**(R(n)/2)+iv.exp(R('.3')*y**2-y**4/24)/R('.54')
    nu=h*(S(q*g)+C4*y**3/6)
    ell=y+C4*nu
    a=q+S(45)*ell**2/2
    assert h*a<1
    d=(2-h*a)/4-y*C4*nu*J**2/12
    assert d>0
    tr=sum(i*i for i in Q)+sum(Q)*y**2+n*ell**4/4
    r=offset/s
    common=iv.exp(-r**2/2)/S(1+r**2)
    F=1+y**2/2
    d4=offset*(1+h*C4*F)
    di=offset*(1+h*S(R(n))*F)
    DG=offset*(1+ell**2/2+h*a*F)
    w=C4*nu+d4
    wmax=S(R(n))*nu+di
    v=J*(C4*nu/2+d4)/S(R(2))
    lam=1+v*v/2+v*S(1+v*v/4)
    quad=h*h*tr/2
    shift=nu*DG/2+h*DG**2/4+h*s*a*DG/(2*S(2*iv.pi))
    linear=h*a*lam/(16*d)
    B=nu/h+DG
    rem=S(3*h*h*n**2*y**2+15*s**6*n**3/36)
    dot=g+q*nu**2+ell**4/6
    r1=S((h*(n*dot+C4**2*C4*B*ell))**2+2*n*h*h*(C4*B*ell)**2+15*s**6*n*n*B*B/36)
    grad=h*(2*(r1+s*S(tr)*rem)+rem**2)/4
    T0=y*d4*w*w/4
    T1=s**3*S(15)*n*(y+2*offset)/24
    T2=s**2*(n*(h*(g+y**4/6)+y*offset)+(C4**2+S(R(2*n)))*y*w)/4
    diff=2*offset*w*w+4*offset*y*w
    T3=s*(y*wmax*w+diff/2)/(4*S(2*iv.pi))
    price=quad+shift+linear+grad+T0+T1+T2+T3
    rho=common*iv.exp(-price)
    if show:
        print('harmonic Gaussian overlap floor',common.a)
        print('quadratic, shift, linear, gradient, trapezoid 0..3',[float(z.b) for z in (quad,shift,linear,grad,T0,T1,T2,T3)])
        print('accepted harmonic lower, marginal bad mass upper',rho.a,hit.b)
    return rho.a,hit.b
if __name__=='__main__':
    assert __debug__
    print('radius, gamma, harmonic, 1/harmonic, bad, bad loss for g=5 n=48')
    for gamma in range(235,315,5):
        j=(R(gamma-235)/80)+5
        rho,eps=harmonic(j,gamma)
        print(float(j.mid),gamma,*[float(x.mid) for x in (rho,1/rho,eps,2*48**2*25*rho*eps/(1-rho))])
    harmonic(show=True)
