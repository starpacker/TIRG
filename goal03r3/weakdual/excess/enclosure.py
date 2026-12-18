"""Upper support away from three analytically charged exceptional sets."""
from mpmath import iv
from fractions import Fraction as F
from functools import lru_cache
R=iv.mpf
def rr(f):return R(f.numerator)/f.denominator
sigma=F('.49')
def charge():
    iv.dps=36
    d=R('1.45')
    t=R('6.8')
    k=iv.sqrt(iv.sqrt(R(45)))
    a=R('3.3')
    B=iv.sqrt(R('.0005'))*(R('7.5')+k*a**3/6)
    # Shift the Gaussian law in the second integration variable only.
    # Hölder with exponent 13 for the likelihood and 13/12 for the event.
    p=iv.exp(6*B**2)*(R('.06754')/rr(sigma))**(R(144)/13)
    # 24 degrees of freedom on shell 45.
    u=R('46.6')*d*d/2
    H=sum(u**j/iv.factorial(j) for j in range(12))*iv.exp(-u)
    # Lipschitz concentration of the fourth norm of the second field.
    Q=iv.exp(-t*t/2)
    fee=11600*(p+H+Q)
    print('translation in white coordinates, D event, shell, fourth norm, excess price',
          *(float(z.b) for z in (B,p,H,Q,fee)))
    return fee.b

@lru_cache(None)
def verify():
    iv.dps=36
    d=R('1.45'); h=d*d; t=R('6.8')
    k=iv.sqrt(iv.sqrt(R(45)))
    l=iv.sqrt(iv.sqrt(R(7)))
    j=iv.sqrt(R(6))
    beta=R('.999935')
    assert iv.log(10)<R('2.31')
    assert -iv.log(1-beta)<R('9.65')
    assert iv.exp(R('.54'))<R('1.72')
    assert R('1.1')*R('1.0001')**122<R('1.114')
    assert iv.log(48)<R('3.88') and 6+iv.log(4)<R('7.4')
    assert 24+iv.log(12)<R('26.5')
    var=R('.002')*(122*R('1.0001')**2+R('1.1')**2)
    # High fourth norm, y≥5. Use the original degree-12 polynomial.
    # Each monomial times the exponential decreases beyond 5.
    e=(R('7.94')*125+15)**2/4000
    G=R('9.65')
    def total(w,initial,e,G):
        r=R('1.114')
        return (8*R('1.72')+w*(initial+16*(9*(e+r*G)+R('1.7')*(e**2+r*(2*e+G)*G)))).b
    assert 12+R('.6')*25-625/R(6)<0
    assert 12*R('25.5')+R('.125')+R('.13')*R('26.5')**2<400
    assert total(iv.exp(R('7.5')-R(625)/24),400,e,G)<2900
    def cell(y0,y1,q0,q1,body):
        y=rr(y1)
        r=rr(q1)*y
        w=iv.exp(R('.3')*r**2-rr(y0)**4/24)
        u=y*y*iv.sqrt(1-rr(q0)**4)
        # Upper fourth power of the low field.
        X=r*r+j*u
        z=min((45*r**4).b,((y+l*d)**4).b,
              (y**4+(2*r*r+6*j*u)*h+3*h*h+4*(u+j*h)*d*iv.sqrt(X)).b)
        V=z+12*r*r*h+6*h*h
        C=k*y**3/6
        A=iv.sqrt((k*z**(R(3)/4)/6+h*r)**2+(r*r*d)**2)
        e=(C+A+15)**2/4000
        L=min(R('26.5').b,(R('3.88')+max(R(0),(V-rr(y0)**4).b)/24).b)
        initial=12*(L-1)+R('.125')+R('.13')*max(L,R('7.4').b)**2
        if not body:return total(w,initial,e,G)
        m=y*(R('.999')+k*R('.082')**2/2)+k*R('.001')*(R('7.5')+C)
        Y=(m**4+6*var*m*m+3*var**2)**(R(1)/4)+t*iv.sqrt(R('.002'))*R('1.1')*k
        D=rr(sigma)+(A**2+(k*Y**3/6)**2)/4000
        p=beta*iv.exp(-D)
        g=max(R('2.31').b,(-D*p+(1-p)*iv.log((1-p)/(1-beta))).b)
        return total(w,initial,e,g)
    box=[(F(0),F('3.3'),F(0),F(1),True),(F('3.3'),F(5),F(0),F(1),False)]
    accepted=0
    largest=R(0)
    while box:
        y0,y1,q0,q1,body=box.pop()
        value=cell(y0,y1,q0,q1,body)
        if value<2900:
            accepted+=1
            largest=max(largest,value)
            continue
        assert max(y1-y0,q1-q0)>F(1,20000),(value,y0,y1,q0,q1)
        if y1-y0>4*(q1-q0):
            ym=(y1+y0)/2
            box.extend(((y0,ym,q0,q1,body),(ym,y1,q0,q1,body)))
        else:
            qm=(q1+q0)/2
            box.extend(((y0,y1,q0,qm,body),(y0,y1,qm,q1,body)))
    print('accepted boxes, largest upper',accepted,largest)
    return charge()
if __name__=='__main__':verify()
