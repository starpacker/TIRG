"""Exact, score-free intervals for 6 a (R_a + sigma R_tau) / chi.
Inputs are proved enclosing bounds on population quantities in one physical box.
"""
from fractions import Fraction as F
import json
import sys

def number(x):
    if isinstance(x,bool) or not isinstance(x,(str,int,F)):
        raise ValueError("use rational strings or integers, never floating-point values")
    return F(x)

def pair(x):
    lo,hi=map(number,x)
    if lo>hi:
        raise ValueError("reversed interval")
    return lo,hi

def check_keys(data, expected):
    if not isinstance(data,dict) or set(data)!=set(expected):
        raise ValueError("expected exactly "+", ".join(expected))

def lag(data):
    check_keys(data,["V","variance","mean","cov_B_sigma_q","integral_LB_sigma_f","absolute_tail"])
    V=number(data["V"])
    s=pair(data["variance"])
    m=pair(data["mean"])
    c=pair(data["cov_B_sigma_q"])
    i=pair(data["integral_LB_sigma_f"])
    tail=number(data["absolute_tail"])
    if V<=0 or s[0]<=0 or tail<0:
        raise ValueError("V, variance must be positive and absolute_tail nonnegative")
    numerator=(c[0]-i[1]-tail-2*m[1]/V,c[1]-i[0]+tail-2*m[0]/V)
    values=[v/t for v in numerator for t in s]
    return min(values),max(values)

def power(data):
    check_keys(data,["P_minus","P_plus","mean_shift_over_chi"])
    minus,plus,shift=(pair(data[k]) for k in ("P_minus","P_plus","mean_shift_over_chi"))
    if min(minus[0],plus[0])<0:
        raise ValueError("stationary powers must be nonnegative")
    # shift=(m_used_in_W-m_true)/chi
    return (minus[0]-plus[1])/2+2*shift[0],(minus[1]-plus[0])/2+2*shift[1]

def decide(data):
    if not isinstance(data,dict) or not data or set(data)-{"lag","power"}:
        raise ValueError("one or both of lag and power required")
    bounds=[{"lag":lag,"power":power}[name](args) for name,args in data.items()]
    lo,hi=max(a for a,b in bounds),min(b for a,b in bounds)
    if lo>hi:
        raise ValueError("incompatible estimates; check units, order, centering and tail")
    sign="POSITIVE" if lo>0 else "NEGATIVE" if hi<0 else "UNRESOLVED"
    return {"quantity":"6 a (R_a + sigma R_tau) / chi","lower":str(lo),"upper":str(hi),
            "interval_sign":sign,"scope":"one box, conditional on certified inputs"}

if __name__=='__main__':
    print(json.dumps(decide(json.load(sys.stdin)),indent=2))
