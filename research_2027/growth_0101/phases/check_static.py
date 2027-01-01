"""Rational fixed-direction energy inequalities for the second deep point."""
from check_terminal import I,F,shells,a,n,C,root,down
beta=F('.234')
G=F('1.22')
rho=F('.556')
gamma=F('.152')
b=F('.216')
zstar=F(3)
def ric(p,E):
    m=512
    h=10**12
    scale=10**12
    P=[None]+[int(((x.lo+x.hi)*scale/2).__floor__()) for x in p]
    error=sum((x-F(P[j],scale)).norm()*16**j for j,x in enumerate(p,1))
    cur=sum(x.norm()*j*(j-1)*16**(j-2) for j,x in enumerate(p,1) if j>=2)
    assert 16*(4096*p[-1].lo-256*p[2].norm()-16*p[1].norm()-p[0].norm())>max(E,0)
    target=((E+error+cur/(8*m*m))*scale*m**4).__ceil__()
    def rhs(i):
        v=((P[4]*i+P[3]*m)*i+P[2]*m*m)*i*i+P[1]*m**3*i
        return ((target-v)*h*h+scale*m**4-1)//(scale*m**4)
    f=0
    t=rhs(-16*m)
    step=2*m*h
    for i in range(-16*m+1,16*m+1):
        u=rhs(i)
        k=(t+f*f+step-1)//step
        for _ in range(32):
            kk=(u+(f+k)**2+step-1)//step
            if kk<=k: break
            k=kk
        assert step*k>=t+f*f and step*k>=u+(f+k)**2
        f+=k
        assert abs(f)<500*h
        t=u
    assert f<=0

def main():
    if not __debug__:
        raise RuntimeError('Do not disable assertions')
    J,g,B,H,_=shells(beta,0,zstar,F(16))
    den=1-C+162*H[2]
    q0=(18*n+18*a*g*F('2.7')-162*(H[0]+G*H[3]))/den
    q1=(18*beta-162*H[1])/den
    assert H[3].hi<0
    print('Q',float(q0.hi),float(q1.hi))
    assert q0.hi<8 and q1.hi<7
    v4=F('2.6')
    goal=F('1.44')
    eta=F('.276')-F('.014')*v4-F('.000035')
    factor=F('.276')/eta
    assert factor*goal<F('1.66')
    assert factor*(7*8+F('1.5')*49+7*goal)<170
    assert factor*(7*G)<10
    _,_,_,Hw,_=shells(beta,0,F('1.66'),F(170))
    hmin=Hw[0]+Hw[1]*F('1.66')+Hw[2]*170+Hw[3]*10
    assert all(x.hi<0 for x in Hw[1:])
    print('weighted heat',float((18*a*hmin).lo))
    assert (18*a*hmin).lo>F('2.30')
    r=(B[3]-18*a*b-162*gamma)/(1-H[3])
    assert (r+162*gamma).hi<0
    p=[18*beta*b-18*a*gamma*g,
        -B[1]-18*beta*gamma-r*H[1]+2*C*gamma*zstar,
        I(-b),-B[2]+(1-C)*gamma-r*H[2]]
    E0=B[0]+18*n*gamma+r*H[0]+C*gamma*zstar**2
    print('E0',float(E0.hi),'P',[float(j.hi) for j in p])
    for i in range(71):
        w=F(i,10)
        f=F('.276')*w-F('.014')*w*w
        poly=[p[0]+18*beta*f,p[1]+rho*w,p[2]-f,p[3]]
        E=E0.hi+rho*(F('-.89')+F('3.20')*w-F('.33')*w*w)-F('2.30')*f
        ric(poly,E)
    certified=F('-.89')+F('3.20')-F('.33')*(v4+F('.0025'))
    print('directional mass',float(certified))
    assert certified>goal>6*beta
if __name__=='__main__':
    main()
