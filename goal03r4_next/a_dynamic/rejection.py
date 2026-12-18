"""A four-step gain via three prior hidden coordinates of rejected proposals."""
from pathlib import Path
from fractions import Fraction
from mpmath import iv
iv.dps=51
R=iv.mpf
sqrt=iv.sqrt
exp=iv.exp
here=Path(__file__).resolve().parent
def constants():
    Q=[1+9*(i*i+j*j+k*k) for i in range(-3,4) for j in range(-3,4) for k in range(-3,4) if i*i+j*j+k*k<=9]
    assert len(Q)==123 and max(Q)==82 and sum(k*k for k in Q)==408471
    assert R('3.34')**4>123
    h=R('.001')
    m=sqrt(2*h)
    A=R('3.1')
    H=R('3.3')
    z=R('.7')
    t=R('.3')
    P=2*h*123
    l=sqrt(t*t+z*z)
    r=sqrt(H*H+t*t+z*z)
    D=100*h+m*r
    U=140*h+m*(R('1.45')*H+R('3.34')*l)
    assert D<R('.252') and U<R('.48')
    base=(2*m*A*3000+2*h*(408471-3*82**2)-1240)/4000
    cost=(U**4+6*P*D**2+3*P**2+2*(3*U**3+3*P*sqrt(R('4.4'))*D))/24
    mean=base-cost
    assert mean>0
    # Lower random variable replaces the conditional quadratic mean by base.
    # Q^2 m may have remaining components in span(P) after conditioning
    # on the selected three axes. Retain its full linear variance.
    sd=(2*h*sqrt(R(2*sum(q**4 for q in Q)))+2*m*82*(109+m*82*r))/4000
    quad=base+sd
    psi=((U+sqrt(P)*R(105)**(R(1)/8))**4+6*(U+sqrt(P)*R(15)**(R(1)/6))**3)/24
    norm=quad+psi
    beta=mean**2/(norm*(1+norm))
    print('mean components, lower',base.a,cost.b,mean.a)
    print('sd, norm, conditional rejection lower',sd.b,norm.b,beta.a)
    unit=1/sqrt(2*iv.pi)
    def box(a,b):return (b-a)*unit*exp(-b*b/2)
    hit=box(A,H)*box(0,t)*box(0,z)*beta
    print('selected rejection mass lower per proposal',hit.a)
    assert sqrt(R('.000998'))*t+R('.000998')<R('.0105')
    assert Fraction('.4895')+Fraction('.0105')==Fraction('.5')
    assert R('.092')**4*R('4.4')/16000<R('2e-8')
    # e=-sqrt(h/2) a^2 X / 2
    a=R('2.28')*(1-R('.99732')**27)/R('2.68')
    e=sqrt(h/2)*a**2*R('.95')/2
    assert e>R('.000037')
    slope=e.a
    c=R('1.76')
    amp=slope/(2*c)
    assert amp<R('.000011')
    single=hit*(amp*slope-c*amp*amp)*z*z/12
    # Under the rectangular minorant the mark is uniform on [0,.7] with
    # independent thinning. Only the z variance of one coordinate is used.
    print('slope, amplitude, conservative gain per initial point per axis',slope,amp.a,single.a)
    return single
def check():
    lines=(here/'reject_prices.txt').read_text('utf8').splitlines()
    a,b=[line.split() for line in lines[:2]]
    assert a[0]=='33' and b[0]=='34' and len(a[2])==len(b[2])==64 and a[2]!=b[2]
    assert all(R(t[3])<R('1e-7') for t in (a,b))
    N,k,n=map(int,lines[-1].split()[-3:])
    assert N==32768 and k==int(a[1])+int(b[1])
    p=R(k)/N
    l=R(n)/1000
    assert 0<l<p<1 and N*(p*iv.log(p/l)+(1-p)*iv.log((1-p)/(1-l)))>40
    stat=R('.000318')
    m=R('.000410521533')
    lost=(stat/R('.007')+30*m)/R('.4895')**2
    # Failure of one subsequent step, under its original passive marginal.
    old=R('.0001072')+R('4e-9')
    action=R('2.175837807e-8')/R('.0011')**2
    assert R('.092')**4*40/16000<R('.0006')**2/2
    common=(R('4.26')/40)**2
    safe=l-lost-old-3*(old+action+common)
    print('per future step, action, common, all',action.b,common.b,(old+action+common).b)
    assert safe>0
    print('static lower, discarded W, guaranteed prefix',l.a,lost.b,safe.a)
    print('extra failure upper',exp(-40).b)
    return safe
if __name__=='__main__':
    assert __debug__
    print('first three proposals, additional deduction',(3*constants()*check()).a)
