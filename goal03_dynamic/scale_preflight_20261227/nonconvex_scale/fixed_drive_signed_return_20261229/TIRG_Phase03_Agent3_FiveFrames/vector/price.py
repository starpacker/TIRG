"""Outward last step of the pressure, signed source and true density calculation."""
from pathlib import Path
import sys
sys.path.insert(0,sys.argv[1])
from ledger import Q,field,one,sqrt_upper,fixed,grid,uppergrid
rho=fixed()
from math import factorial
z=Q('.47')
sec=Q('1.652')
ez=sum((-z)**k/factorial(k) for k in range(16))
assert Q("9.665")-ez<2*sec*(Q("2.268")+z)
mom=one(Path(sys.argv[4]).read_text().splitlines(),'r2 ')
aa=field(mom,'r2')[1]
bb=field(mom,'r2W')[0]
cc=field(mom,'r2W2')[1]
dd=field(mom,'dW7')[1]
assert aa<80 and bb>27 and cc<47 and dd<Q('.106')
price=sec*(sqrt_upper(cc-2*z*bb+z*z*aa)+dd)
# |D(rho n)| under the same y at each point. Supremum for y>=8 is at y=8.
L=16
def scale(a,b):
    exp=sum(a**j/factorial(j) for j in range(21))
    return rho*(1+Q(2,3)/L*b*(9+sqrt_upper(24*Q('66.019')*b)))/exp
scale_cap=max(scale(Q(i,500),Q(i+1,500)) for i in range(4000))
grad=sqrt_upper(scale_cap*(Q('400.728')**2+L*Q('130.081')**2))
print('shifted price, simultaneous density and gradient caps',uppergrid(price),uppergrid(scale_cap),uppergrid(grad))
def verify(path,label):
    rows=Path(path).read_text().splitlines()
    a=one(rows,'defect 0 ')
    assert field(a,'negative')[1]<Q('.028617') and field(a,'double')[1]<Q('.002182')
    R=one(rows,'defect 1 ')
    S=one(rows,'defect 2 ')
    # Source of rank nine left out of the lower system. Add in norm, do not
    # assume orthogonality with the rank-nine Galerkin defect.
    r0=field(R,"total")[1]
    low7,_=one(rows,"through 7 ").split("7 ")[1].split("] ")
    d7=field("part "+low7+"]","part")[0]
    t=field(one(rows,"source n=9 "),"total")[1]
    assert 0<d7<r0
    r=sqrt_upper(r0**2+t**2+2*t*sqrt_upper(r0**2-d7**2))
    # Improved error from density §2, plus the three low ranks.
    eps=Q('.002182')*sqrt_upper(rho)+sqrt_upper(Q('124.650'))*Q('.028617')
    u=(eps*sqrt_upper(rho)+rho*Q('.053')+price)*r
    u+=50*field(R,'low')[1]+sec*max(map(abs,field(one(rows,"pW cross "),"cross")))
    v=Q('.2')*field(S,'low')[1]+Q('.235')*field(S,'total')[1]
    p=one(rows,'pressure norm ')
    sd=field(p,'norm')[1]
    y=one(rows,'mean and centered b cross ')
    l,h=y.split("cross ")[1].split("] ")
    mm=max(map(abs,field("mean "+l+"]","mean")))
    b1,b2=field('cross '+h,'cross')
    w=313*sqrt_upper(sd**2+mm**2)+min(402*sd,grad*field(p,'Hminus')[1])
    a1,a2=field(one(rows,'center '),'center')
    lo=a1-b2-u-v-w
    hi=a2-b1+u+v+w
    print(label, 'u,v,nu fees',uppergrid(u),uppergrid(v),uppergrid(w))
    print('normalized',grid(lo),uppergrid(hi))
    if label=='slope':
        print('true slope',grid(2*lo),uppergrid(2*hi))
        assert 2*lo>Q('.01847520') and 2*hi<Q('.05857663')
    else:
        print('signed part before propagation remainder',grid(2*Q('.003274977')*lo),uppergrid(2*Q('.003274978')*hi))
        assert lo>Q('.00887567') and hi<Q('.03257876')
    return lo
lag=verify(sys.argv[2],'lag')
verify(sys.argv[3],'slope')

# Joint orbit-averaged current test at total jump order exactly two.
v=Path(sys.argv[5]).read_text().splitlines()
u0,u1=[field(one(v,'degree '+j+' keys '),'vector')[1] for j in ['0','1']]
assert u0<Q('3.975e-7') and u1<Q('1.512e-5')
tail=sqrt_upper(rho)*(2750*u0+55*u1)
print('orbit-averaged absolute two-jump fee',uppergrid(tail))
print('lower bound including two jumps',grid(lag-tail))
assert lag-tail>Q('.0029375') and tail<Q('.00593816')
