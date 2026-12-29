"""Outward last step of the pressure, signed source and true density calculation."""
from pathlib import Path
import sys
sys.path.insert(0,sys.argv[1])
from ledger import Q,field,one,sqrt_upper,fixed,grid,uppergrid
rho=fixed()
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
    sp=eps+sqrt_upper(rho*sum(Q(x)**2 for x in ('.011','.289','.053')))
    assert sp<Q('1.24')
    u=(sp*sqrt_upper(rho)+Q('1.92')*Q('6.577'))*r
    u+=Q('8.71')*field(R,'low')[1]+Q('1.92')*max(map(abs,field(one(rows,'pW cross '),'cross')))
    v=Q('.2')*field(S,'low')[1]+Q('.235')*field(S,'total')[1]
    p=one(rows,'pressure norm ')
    sd=field(p,'norm')[1]
    y=one(rows,'mean and centered b cross ')
    l,h=y.split("cross ")[1].split("] ")
    mm=max(map(abs,field("mean "+l+"]","mean")))
    b1,b2=field('cross '+h,'cross')
    w=313*sqrt_upper(sd**2+mm**2)+min(402*sd,2690*field(p,'Hminus')[1])
    a1,a2=field(one(rows,'center '),'center')
    lo=a1-b2-u-v-w
    hi=a2-b1+u+v+w
    print(label, 'u,v,nu fees',uppergrid(u),uppergrid(v),uppergrid(w))
    print('normalized',grid(lo),uppergrid(hi))
    if label=='slope':
        print('true slope',grid(2*lo),uppergrid(2*hi))
        assert 2*lo>Q('.015297')
    else:
        print('signed part before propagation remainder',grid(2*Q('.003274977')*lo),uppergrid(2*Q('.003274978')*hi))
        assert lo>Q('.00699')
    return lo
verify(sys.argv[2],'lag')
verify(sys.argv[3],'slope')
