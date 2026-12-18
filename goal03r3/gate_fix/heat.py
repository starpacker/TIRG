"""Repair the shifted heat-flow example with 030 and 042 deterministic moments."""
from mpmath import iv
from fractions import Fraction as F
iv.dps=45
R=iv.mpf
sqrt=iv.sqrt
def size(x):return float(x.b)
def verify():
    g=R('.692')
    r=R('.035')
    c=R(1)/3
    d=1-R('.4')*r
    h=R('1.061')
    alpha=R('.035')
    delta=R('.0961')
    tiny=R('.00115')
    assert (iv.exp(R('.116'))-1)/R('.116')<h
    assert (iv.exp(R('.116'))-1-R('.116'))/R('.116')**2<R('.53')
    for k in range(657,1000):
        t=R(k+1)/1000
        z=R(k)/1000
        b=((t-g+r)**2+max(R(0),(t-g-r).b)**2)/2
        assert b<delta+R('1e-17')
        assert b*(1/z**2-R('.4'))**2<alpha
    # Legacy trigger checks. The final corrected trigger below uses the
    # tighter prefix comparison checked by verify.py.
    s=R('1.37')
    L0=R(3)
    tail0=R('288e-9')
    z=R('4.4')
    normal=iv.exp(-z*z/2)/sqrt(2*iv.pi)/z
    assert (R('.016')*normal+R('131e-9'))*L0/R('2.521')+2*L0*R('4e-9')<tail0
    assert R('.21')*L0/R('2.521')<g*R('.403')
    for rho,coef in [(R(31)/32,R('.601')),(R(4)/5,R('.528'))]:
        assert coef*L0*(1+(2*L0)**(-rho))<g*8*R('.403')
    v=R('2.521')
    assert L0*(1-iv.exp(-2*s))>s
    assert L0/v*(-iv.log(iv.exp(-s)+(1-iv.exp(-s))*iv.exp(-v)))>s
    shift=lambda k:R('2.28')/R('2.68')*(1-R('.99732')**k)
    assert shift(27)<R('.06')
    w0=shift(27)/R('.16')
    w1=shift(42)/R('.16')
    eps=R('.0005')
    gap=R('.000067')
    var=R('5.132e-9')
    m0=(1+eps)*(R('.000466')-gap*w0+(w1-w0)*(sqrt(gap**2+var)-gap)/2)
    m0+=(1+1/eps)*R('1e-7')*(shift(42)**3/R('.12'))**2
    s0=(1+eps)*((1-w0)*sqrt(R('3.8e-8'))+w0*sqrt(R('2.683e-8'))+(w1-w0)*sqrt(var))
    m=R('.000445')
    s=R('.000198')
    print('actual clock surrogates',m0.b,s0.b)
    assert m0<m and s0<s
    W=m*m+s*s
    # Deterministic static cap.
    for k in range(4000):
        x,y=R(k)/1000,R(k+1)/1000
        assert iv.exp(y*y/2-x**4/24+R('.12')*y+R('.0036'))<R('6.2')
    assert 4-4**3/6+.12<0
    assert R('6.2')*(8+1/(4*R('1.39')))+iv.exp(R('1.5'))*(R('1.37')+R('.007')/R('.6')+R('.034')/R('.6')**2)<62
    assert 4*iv.exp(-R('9.22'))<R('.0004')
    X0=R('.019')
    Y0=R('.0036')
    # Affine majorants, entries multiply (E D, E D^2, 1) in that order.
    x=[R(1),R(0),R(0)];y=[R(0),R(1),R(0)]
    J=[R(0),R(0),R(1)]
    def at(x):return x[0]*X0+x[1]*Y0+x[2]
    heat=[R(0),R(0),R(0)]
    C=B=b=H=H1=R(0)
    for j in range(16):
        q=sqrt(at(y)-at(x)**2)
        L=at(x)/q
        assert m-s*L>0
        for i in range(3):
            mix=(m-s*L)*x[i]+s*y[i]/(2*q)+s*(1+L*L)/2*q*J[i]
            cost=mix+d*d*W*J[i]
            heat[i]+=d*d*cost+R('.4')*r*r*m*J[i]
            y[i]+=12*d*d*cost
            x[i]+=2*d*d*m*J[i]
        t=shift(27+j)
        C+=2*sqrt(sqrt(W)*R('4.26')/16000)*t**2
        B+=R('3.37')/16000*t**4
        b+=R('.53')*(sqrt(2*sqrt(W))+tiny)**4+2*R('3.37')/16000*t**4
        H+=R('1.04')*h*(2*m+25*tiny**2)
        H1+=R('1.04')*h*2*s
    q=sqrt(at(y))
    w=[alpha*(H*u+H1*sqrt(delta/alpha)*(u/q+j*q)/2) for u,j in zip(y,J)]
    cost=sqrt(at(w))
    d0=(1-g-r)*sqrt(b)
    assert 4*(3*g-1)>1/c and d0>0
    slope=[(cost+d0)*(v/cost+d0*j)/(4*(3*g-1)-1/c) for v,j in zip(w,J)]
    p=sqrt(at(x))
    cross=[C*(v/p+j*p)/2 for v,j in zip(x,J)]
    trigger=R(16)*(g*R('.000030919527')+R('.000001276973'))
    ans=[a+b1+c1+(B+trigger)*j for a,b1,c1,j in zip(heat,slope,cross,J)]
    for name,values in [('heat',heat),('slope',slope),('cross',cross),('total',ans)]:
        print(name,'D, D^2, constant',*map(size,values))
    print('trigger B',size(trigger),size(B))
    b,z,u=ans
    assert z<R('.034')
    t=max((b-R('.007')).b,R(0))
    extra=t*t/(4*(R('.034')-z))
    print("difference and corrected constant",extra.b,(extra+u).b)
    return (extra+u).b
if __name__=="__main__":assert verify()<R('.000581498')
