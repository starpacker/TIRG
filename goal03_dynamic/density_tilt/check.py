"""Exact form and transfer obstruction for a continuum of Hodge tilts."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import factorial
import json
here=Path(__file__).resolve().parent
assert __debug__
def read(k):return json.loads((here.parent/(k+'.json')).read_bytes())
def low(x):
    v=x*10**16//1
    return ('-' if v<0 else '')+f'{abs(v)//10**16}.{abs(v)%10**16:016d}'
def exp_lower(x):return sum(x**i/factorial(i) for i in range(19))
m,b=F('2.974'),F('.824')
def witness():
    xyz={361*i+19*j+k:9*(i*i+j*j+k*k) for i,j,k in product(range(-3,4),repeat=3) if i*i+j*j+k*k<=9}
    shell=Counter(xyz.values())
    assert len(xyz)==123 and shell[72]==12
    s=sum(n/(m+k) for k,n in shell.items())
    t=sum(n*k/(m+k) for k,n in shell.items())
    e1=m-1-(s+b*b)/2
    e0=t/50-b*(1+s/2)-b**3/6
    y={k:F('.895') for k,v in xyz.items() if v==72}
    y[0]=F('-2.545')
    h=Counter()
    for i in y:
        for j in y:h[i+j]+=y[i]*y[j]
    power=h[0]
    sq=sum(z*z for z in h.values())
    c=F()
    for i,v in y.items():
        for j,w in y.items():
            k=-i-j
            if k not in y:continue
            K=xyz[i],xyz[j],xyz[k]
            a=sum((m+r)*(sum(K)-2*r) for r in K)/sum(m+r for r in K)/300-b/6
            c+=v*w*y[k]*a
    # Three possible contractions at a zero mode in the ordered triple.
    c-=y[0]*sum(n/(m+k)*(m*k/(50*(3*m+2*k))-b/2) for k,n in shell.items())
    val=e0*y[0]+e1*(power-s)/2+c-(sq-6*s*power+3*s*s)/24
    assert val>F('6.6')
    return dict(field_y0=str(y[0]),shell72=str(y[next(k for k in y if k)]),
                mass=str(power),quartic=str(sq),F_lower=low(val))
def run():
    form=read('density_form/checked')
    E0,E1=map(F,form['h_energy'])
    s0,s1=map(F,form['h_norm2'])
    C0,C1=map(F,form['graphs']['cross'])
    N0,N1=map(F,form['graphs']['energy'])
    sigma=F(read('cubic_control/gram')['rows']['current']['no_pass_if_sigma_at_least'])
    limit=1+sigma*sigma
    assert limit<F('4.13')
    field=witness()
    t=F(3,4)
    l=F('.22')
    slack=t*E0+t*t*C0-t*t*E1-l*(2-l)*(E1+2*t*C1+t*t*N1)/4
    k=t*t*E0/(1+t*t*s1)
    small=m/(m-k)
    assert slack>0 and m>k>F('2.33959') and small>limit
    y=F('6.6')
    large=1/(1/exp_lower(l*y)+s1/y**2)
    assert large>F('4.24')>limit
    # General clipped reference, using |Phi| <= |F|, Phi(0)=0, 0<=Phi'<=1.
    assert s1<4*F('.11')**2
    d=F('1.6')
    assert (1+F('.11'))*d*d>s1*(1+d)
    clip=1/((1+F('.11')-s1*(1+d)/d**2)/exp_lower(d)+s1/d**2)
    assert clip>limit
    return dict(sigma_ceiling=str(sigma),required_product_below='4.13',field=field,
        small_slope_max=str(l),test_slack_lower=low(slack),necessary_form_k_lower=low(k),
        small_slope_product_lower=low(small),unclipped_product_lower=low(large),
        general_cap_min=str(d),general_cap_product_lower=low(clip),
        arbitrary_weighted_directional_test_excluded=False,physical_sign=None)
if __name__=='__main__':print(json.dumps(run(),indent=1))
