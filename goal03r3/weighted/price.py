"""Full same-field price given two T4 rms enclosures. Does not assert their values."""
from pathlib import Path
import sys
from math import factorial
from mpmath import iv
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'witness'))
from observer import coefficients,num
import mixed
R=iv.mpf
iv.dps=45
sq=iv.sqrt
def show(*v):print(*[float(x.b) if hasattr(x,'b') else x for x in v])
# bridge bounds outward; checked against the frozen row reductions.
d4=list(map(R,['.474314','.455066','.435090']))
g4=list(map(R,['.549428','.549526','.550011']))
Z=R(['1.273945','1.312916'])
Fe,Fo=R('.002307456'),R('.002315679')
def fhigh():
    c=list(map(num,coefficients()))
    q=[R(i) for i in (10,19,46)]
    p=[3,6,12]
    const=R('.0026')
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        # Pairs from different shells. X_j X_k in L28; X_i in L28.
        m=p[j]+p[k]
        u=(R(factorial(m+27))/factorial(m-1))**(R(1)/28)/(2*sq(12*q[j]*q[k]))
        v=(R(factorial(p[i]+13))/factorial(p[i]-1))**(R(1)/28)/sq(p[i]*q[i])
        const+=abs(c[i])*(u*d4[i]+v*g4[i])
    return const
def prices(t4e,t4o,D='1.7',display=True,primary=None):
    assert D in ('1','1.3','1.7','2')
    if primary is None:
        with mixed.np.load(mixed.here/'mean.npz') as ar:primary=mixed.check(ar,True)
    t=R(D)
    eta=R({'1':'4.224e-8','1.3':'7.660e-9','1.7':'9.889e-10','2':'2.811e-10'}[D])+R('2.638e-9')
    # L1 -> L(7/5) interpolation with L(12/5); 5/7 = 25/49 + (24/49)(5/12)
    high=fhigh()
    tv=high*(2*eta)**(R(25)/49)*(R('2.367305')+iv.exp(R('1.4')*t))**(R(24)/49)
    # First four Hermite degrees at D>=1 have no more error than at D=1;
    # the remaining degrees are bounded using the uncapped exponential.
    ae=sq(R('.000003191')**2+R('.000000495')**2)
    ao=sq(R('.000004345')**2+R('.000000955')**2)
    re=R(t4e)+ae
    ro=R(t4o)+ao
    # triangular powers of the one-step norm
    a=iv.exp(t/32)
    mult=sq(4*sum((a**i-1)/(a-1) for i in range(48,64)))
    werr=mult*sq(re**2+ro**2)
    clip=R(27)/256*R('2.106')**4/8**3
    f2=sq(Fe**2+Fo**2)
    cost=(werr+clip)*f2
    proxy=R('.0026')-(R(primary.numerator)/primary.denominator+8*R('1.722529e-7'))/Z
    one=proxy-tv-cost
    fee=sum(map(R,['.000069701','.000377222','.000466108','.000002681']))
    y=one-fee
    lower=2*R('.004')**2*max(R(0),y.a)**2/R('.000133602575')
    if display:
        print('D, t4e and t4o assumption',D,t4e,t4o)
        show('F high, transfer, forward multiple, werr, clip, product cost',high,tv,mult,werr,clip,cost)
        show('same-field proxy lower, one lower, normalized lower, KL lower',proxy.a,one.a,y.a,lower.a)
    return y.a,lower.a
if __name__=='__main__':
    for d in ['1','1.3','1.7','2']:prices(*sys.argv[1:3],D=d)
