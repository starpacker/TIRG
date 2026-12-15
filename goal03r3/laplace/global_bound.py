"""Interval certificate. No pilot, Monte Carlo, optimizer or trajectory data."""
from mpmath import iv
iv.dps=45
T=iv.mpf
R=T(150)
k=273142370
J=14486666
H=T(166)
def acosh(x):return iv.log(x+iv.sqrt(x*x-1))
def asinh(x):return iv.log(x+iv.sqrt(x*x+1))
def shape(t):
    return 2*k*acosh(t/R)-T('.06249')*t**4,2*k/iv.sqrt(t*t-R*R)-T('.24996')*t**3
def g(x):
    z=(x/H)**4
    return J*iv.log(abs(1-z)),4*J*x**3/(x**4-H**4)
def edge(t,v):
    u=T('.00025')*t**3-T('.954')*t-v
    assert u>0
    return 250*u*u,500*u*(T('.00075')*t*t-T('.954')),-500*u
def second(x):
    u=T('.0002475')*x**3-T('2.66')*x
    assert u>0
    return 250*u*u,500*u*(T('.0007425')*x*x-T('2.66'))
def ceilings():
    for i,(t,v) in enumerate([('163','138.55'),('162.7157016','119.162474'),('170.38667655','170.38667655')]):
        t,v=T(t),T(v)
        A,B=shape(t)
        C,D,E=edge(t,v)
        if i==0:
            L,M=g(v)
        elif i==1:
            L,M=second(v)
            assert L+M*(110-v)<0
            L,M=-L,-M
        else:
            L,M=g(t)
        value=A-C+L
        tax=250*abs(B-D)+700*abs(M-E) if i<2 else 250*abs(B-D-E+M)
        print('support',i,value,'upper',value+tax)
        assert value+tax<16700000
    x=R**2
    assert (T('.0002475')*x-T('2.66'))*(T('.0007425')*x-T('2.66'))>T('.00025')*x-T('1.954')
    assert 2*T('.0002475')*T('.0007425')*x-4*T('.0002475')*T('2.66')>T('.00025')
    assert 2*k*acosh(400/R)+g(T(400))[0]-second(T(700))[0]<-10**10
    A,B=shape(T(400));L,M=g(T(400))
    print('beyond 400',A+L,B+M)
    assert A+L < -600000000 and B+M < -10**7
    # increments for width 1e-6 cells (first t, first landing v)
    assert T('1e-6')*(T('.24996')*401**3+500*16000*122+second(T(701))[1])<100000
    assert T('.0408')*24*(1+T('1e-6')/R)**4<T('.98')
    assert 2*k*acosh(400/R)+g(T(400))[0]<T('1e9')
def source():
    t=T(163);u=T('.85');a=T('.282');b=T('.2');h=T('.001')
    C=a**3/6+a*(b*b+u*u)/2
    D=b*(a*a+u*u)/2+b**3/4
    E=u*(a*a+b*b)/2+u**3/4
    f=81*b*b+45*u*u
    W=a**4+6*a*a*(b*b+u*u)+T('1.5')*(b**4+u**4)+6*b*b*u*u
    q=(h*C-T('.999')*a/t**2)**2+(h*D-T('.918')*b/t**2)**2+(h*E-(1+T('.954')*u)/t**2)**2
    F=250*q*t**6+W*t**4/24+(a*a/2+41*b*b+23*u*u)*t*t
    D0=edge(t,u*t)[0]+250*t*t*(a*a+b*b)+T('.0625')*t**4+23*t*t
    gain=T('.01')*t**4*f*(h*C*t-a/t)-T('1e-7')*f*f*t**4
    signal=2*k*acosh(t/R)+g(u*t+T('1e-10'))[0]+gain
    print('positive after 20000 nats overhead',signal-F-20000,signal-D0-20000)
    assert signal-F-20000>19000000 and signal-D0-20000>19000000
    assert q<T('.00027')**2 and a*a+b*b+u*u<1 and f<40
    assert second(t*u-T('.001'))[0]>10000
    assert 246*12*iv.log(T(10))+62*iv.log(2*iv.pi)<10000
def gaussian():
    # Concave upper envelopes for the conditional complex Gaussian inverse norm.
    v=T('.000224')
    for j,(M,r,d) in enumerate([('150','129','37'),('233.75','109.1','30.2')]):
        M,r,d=map(T,(M,r,d))
        A=4*k/iv.sqrt(R*R+(M+r)**2)
        B=8*J/(H+M+d)
        C=4*k*asinh((M+r)/R)+8*J*iv.log(1+(M+d)/H)-A*(M+r)-B*(M+d)
        C+=v*(A*A/3+B*B)/(4*T('.999'))
        P=A+B+1
        if not j:
            C+=P*R
        else:
            D=T('.999')*T('.06249')
            C+=3*P*(P/(4*D))**(T(1)/3)/4
        print('complex inverse, exponential cost',j,C)
        assert C+1000<1471000000
    # Polynomials in the two endpoint radii: 1+M+r1+r2 <= (1+M)(1+r1)(1+r2).
    assert 4*iv.log(4)<10
    # final exponent includes both the positive and negative orientation
    assert 1471000000-2*18999999<1434000000
if __name__=='__main__':
    ceilings()
    source()
    gaussian()
    print('common log lower > -1434000000 (subject to arrival and projection lemmas)')
