"""One-box signed accounting and rigorously rounded logarithmic intervals."""
from fractions import Fraction as F
from math import ceil
from decimal import Decimal, getcontext
from pathlib import Path
import json
getcontext().prec=58
here=Path(__file__).resolve().parent
def read(s):
    return json.loads((here.parent/(s+'.json')).read_bytes())
def dec(x):
    return str(Decimal(x.numerator)/Decimal(x.denominator))
def down(x):
    return dec(F(x*10**22//1,10**22))
def log(x):
    # log x = log(x/2^i)+i log 2. Remainder of the atanh series has positive terms.
    def ln(y):
        assert 1<=y<=2
        u=(y-1)/(y+1)
        v=sum(2*u**k/k for k in range(1,52,2))
        return v,v+2*u**53/(53*(1-u*u))
    i=x.numerator.bit_length()-x.denominator.bit_length()
    if F(2)**i>x:i-=1
    a,b=ln(x/F(2)**i)
    c,d=ln(F(2))
    return a+min(c*i,d*i),b+max(c*i,d*i)
def contrast(A,B):
    a,b=map(F,A)
    c,d=map(F,B)
    lo=log(a/d**2)[0] if a else None
    hi=log(b/c**2)[1] if c else None
    def upper(x):
        return dec(F(ceil(10**12*x),10**12)) if x is not None else '+inf'
    return dict(R=[dec(F(10**12*lo//1,10**12)) if lo is not None else '-inf',upper(hi)],
                width_upper=upper(hi-lo if hi is not None and lo is not None else None))
def main():
    assert __debug__
    old=read('hodge/account')
    row=read('channel/rescale')
    e=read('channel/edge')
    tab=old['camera_KL_nats']
    for k,v in tab.items():
        a=F(e['KL_lower']) if k=='B' else F()
        b=F(row[k]['upper'])
        x,y=map(F,v['I_0_ss'])
        assert x<=a<b<y
        v['I_0_ss']=[dec(a),dec(b)]
        for label,start in [('initial_0_ss_minus_0_start','I_0_start'),('direct_0_ss_minus_h_start','I_h_start')]:
            j,l=map(F,v[start])
            v[label]=[dec(a-l),dec(b-j)]
    law={k:contrast(tab['A'][k],tab['B'][k]) for k in ('I_h_start','I_0_start','I_0_ss')}
    V=[row['Bochner']['lower'],row['full']['upper']]
    oldrisk=F(old['conditional_failure_upper'])
    f=read('force_cv/costs')['risk']
    h=read('channel/rates')
    risk=oldrisk+F(f['added_conditional_failure_upper'])+F(h['extra_risk'])
    cap=F(read('force_cv/checked')['norm_upper'])/2
    trial=old['A_witness']
    S=F(trial['static_floor'])
    assert F(V[1])<F('1.082327')**2
    trial.update(direct_L2_sufficient=down(S/F('1.082327')),centered_L2_multiplier=dec(cap),
                 conditional_L2_if_center_nonnegative=down(S/cap))
    history=read('channel/orbit')['best']
    return dict(scope=old['scope'],V=V,whole_path_KL=[dec(F(z)/F('62.5')) for z in V],
      camera_KL_nats=tab,contrast_log_A_minus_twice_log_B=law,
      centered_ten_leg_only={k:history[k] for k in ['p','q','early','late','cost']},
      A_witness=trial,B_witness_M2=e['M2'],auxiliary_checks=f['pilot']+f['main']+h['checks'],
      conditional_failure_upper=dec(risk),new_physical_draws=0,confirmation=False,
      reopen=False,gate_D=False)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
