"""A posteriori bound from binary64 operation counts, then the rational frequency dual."""
from balance import *
from math import factorial as fac,comb
from fractions import Fraction as Rat
def receipt(k):
    return json.loads((desk/(k+'.json')).read_bytes(),parse_float=lambda v:Rat.from_float(float(v)))
def transport(edges,force):
    out=[F()for k in range(11)]
    for i,x in enumerate(edges):
        for j,y in enumerate(force):
            for a in range(min(i,j)+1):
                d=i+j-2*a
                out[d]+=x*y*comb(i,a)*comb(j,a)*fac(a)*root(F(fac(d),fac(i)*fac(j)))
    return out
def run():
    basis=receipt('../density_full_mark/gradient')
    slots=receipt('../density_slot_error/checked')
    input_defect=F(slots['bounds']['rounded_sum']['scalar'])
    assert input_defect<F('9e-11')
    weak=receipt('push');low=receipt('exact_low')
    check=receipt('check');cross=receipt('lateral')
    assert weak['source']==basis['sha256']==slots['gradient']==cross['source']
    assert low['source']==weak['sha256'] and low['control']==receipt('floor')['control']
    assert check['independent']['rows']==165966
    rate=receipt('../density_full_mark/raised')['rows']
    u=F(1,2**52)
    def cap(n):return n*u/(1-n*u)
    counts=list(map(sum,zip(*weak['visits'])))
    extras=10745*5*((123**2+3*123+2)//6+62)+847*4*((123**2+3*123+2)//6)
    assert max(counts)<150000000 and extras<160000000
    assert basis['orders'][8]*28+basis['orders'][7]*7<60000000
    assert cross['spectators']*62<10**9
    assert cap(200000000)<F('1e-7') and cap(2*10**9)<F('1e-6')
    # An upper enclosure for the absolute-coefficient terminal force (see proof).
    P=[F(8),F(10),F(2),F(2)]
    assert sum(P)==22
    a=[F(1),F(2),F(4),F(15),F(16),F(17),F(8),F(12)]
    pp=F(1,10**6)
    mag=lambda x:root(x/(1-pp))
    for x,t in zip(a,basis['terms'][1:],strict=True):
        assert mag(t[5])+F('1e-6')<x
        assert max(mag(t[i]) for i in [1,2,4])<100
    trial=[F(y)for y in low['gradients']]
    b=[F(0)]*3+trial[3:]
    # The control is only used for ranks six and seven.
    power=transport(a,P);ctrl=transport(b,P)
    rel=F('1e-7')
    direct=[x*rel for x in power[:6]]
    low_price=direct[0]+root(F('66.097562625927291'))*(F(low['negative'])+
        root(sum(v*v/F('2.974')/n for n,v in enumerate(direct)if n)))
    low_price+=root(F('1.1807880010842570'))*input_defect
    error=[rel*(power[k]+ctrl[k]) for k in [6,7]]
    high=[mag(check[str(n)]['neg2'][-1])+error[n-6]for n in [6,7]]
    x=cross['pair_squares']
    # For the diagnostic triangle, each unsymmetrized segment is charged
    # separately. For the computed signed pair only its rounding is charged twice.
    eight=mag(x[3])+mag(x[4])+mag(rate[2][0][2])+3*rel*power[8]
    nine=mag(rate[3][0][2])+mag(rate[4][0][1])+2*rel*power[9]
    ten=mag(rate[4][0][2])+rel*power[10]
    high.extend([eight,nine,ten])
    caps=['1.1815','.623','2.943','1.571','1.393']
    assert all(v<=F(t)for v,t in zip(high,caps,strict=True)),list(map(float,high))
    z=evaluate(caps,[-6155729620,-562920336,-1333546894,1201710164])
    price=low_price+F(z['total'])
    lo,hi=map(F,low['constant'])
    return dict(depth=dict(drifts=counts,controls=extras),envelope=list(map(upward,power)),
        control_envelope=list(map(upward,ctrl)),low_fee=upward(low_price),
        high=list(map(upward,high)),dual=z,total=upward(price),
        center=low['constant'],interval=[downward(lo-price),upward(hi+price)],
        mark=None,physical_sign=None,reopen=False,gate_D=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
