"""An L2 residual cost for the signed stationary curl resolvent. Exact rational proof."""
from itertools import product
from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
import json

here=Path(__file__).resolve().parent
def rate(k):
    return 9*sum(i*i for i in k)
modes={k:rate(k) for k in product(range(-3,4),repeat=3) if rate(k)<=81}
def ceil(x):
    return -(-x//1)
def top(x,n=18,lower=False):
    scale=10**n
    k=x*scale//1 if lower else ceil(x*scale)
    return ('-' if k<0 else '')+str(abs(k)//scale)+'.'+str(abs(k)%scale).zfill(n)
def up_root(x,n=2):
    k=10**23
    y=ceil(x*k**n)
    lo=0
    hi=1
    while hi**n<y:hi*=2
    while hi-lo>1:
        z=(lo+hi)//2
        if z**n<y:lo=z
        else:hi=z
    assert lo**n<y<=hi**n
    return F(hi,k)

def moment(weight):
    # Recover the first three radial moments. Use W6 once only.
    q=[F('2.974')+k for k in modes.values()]
    m=F('.824')
    mean=sum(1/j for j in q)+m*m
    var=2*sum(1/j**2 for j in q)+4*m*m/q[61]
    third=8*sum(1/j**3 for j in q)+24*m*m/q[61]**2
    assert q[61]==min(q)
    W=F(json.loads((here.parent/'ten/radii.json').read_bytes(),parse_float=F)['W']['6'])
    r3=(up_root(mean**3+3*mean*var+third,6)+W)**6
    moments=[F(1),F('4.313'),up_root(F('4.313')*r3),r3]
    for j in range(4,68):
        moments.append((123+2*(j-2))*moments[j-2]/F('.16'))
    # t_j = λ^j m_{j+1}/j!. Ratio across parity is decreasing.
    def term(j):
        return weight**j*moments[j+1]/factorial(j)
    ratio=weight**2*(123+2*65)/(F('.16')*65*66)
    assert term(66)==ratio*term(64) and ratio<1
    ans=sum(term(j) for j in range(64))+(term(64)+term(65))/(1-ratio)
    return ans,top(r3)

def cert():
    assert __debug__
    K=F(35512,455)
    # Confirm the convolution weight directly.
    g=F(1,50)
    eta=F('0.30')
    lam=F('.02634')
    z=g*g*K/(4*eta)
    assert F('1.9757')*lam>=2*z and 0<lam<F(1,2)
    gap=2-123*lam+9*(1-eta)
    assert gap>5
    curl={i:F() for i in modes}
    conv={i:F() for i in modes}
    for i,j in product(modes,repeat=2):
        k=tuple(a+b for a,b in zip(i,j))
        if k not in modes or modes[k]==0:continue
        r,s=modes[i],modes[j]
        conv[k]+=F(2*modes[k],r+s)
        D=2-123*lam+(1-eta)*(r+s)
        assert D>=gap
        curl[k]+=2*g*g*(r-s)**2/D
    assert max(conv.values())==K
    radial,r3=moment(lam)
    factor=max(curl.values())
    # E |X_j|^2 >=1/(1+k_j+E R/2+V_j/4), plus mean squared for the real zero mode.
    # For k=0 apply the score bound to the centered variable.
    p=lambda k:1/(1+k+F('4.313')/2+F('1.631')/4)
    paid=factor*(radial-F('.654')**2)-sum((factor-curl[k])*p(v) for k,v in modes.items())
    assert paid>0
    C=up_root(paid)
    uni=up_root(paid/gap)
    # Compare a directed static residual against the unchanged curvature floor.
    floor=F('5.4e-6')
    poles={str(k):top(up_root(paid/(2-123*lam+(1-eta)*k))) for k in [9,27,54,63,90,162]}
    # Calibration of δ_B on the only exposed wedge that reads the hidden triad.
    a,d=(1,0,0),(-1,-1,0)
    coeff=4*g*(modes[a]-modes[d])
    assert coeff==F('-.72')
    return dict(eta=str(eta),weight=str(lam),min_pair_dissipation=str(gap),
        radial_third_upper=r3,weighted_radial_mean_upper=top(radial),
        max_curl_shell_weight=top(factor),weighted_curl_dual_upper=top(C),
        uniform_L2_price=top(uni),price_for_min_pair_energy=poles,
        illustrative_L2_sufficient_if_static_term_zero=top(floor/uni,21,True),
        illustrative_D_inverse_norm_if_static_term_zero=top(floor/C,21,True),
        delta_B_zero_lag_multiplier=str(coeff),
        actual_finite_lag_residual_L2=None,actual_A_sign=None)
if __name__=='__main__':
    print(json.dumps(cert(),indent=2))
