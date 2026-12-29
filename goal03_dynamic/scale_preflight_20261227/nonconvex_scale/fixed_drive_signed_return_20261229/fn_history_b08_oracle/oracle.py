"""Standalone rational scalar convolution enclosure. No physics imports."""
from fractions import Fraction as Q
from math import factorial
import argparse,json
import sys
sys.set_int_max_str_digits(0)
from collections import defaultdict

def rat(x):
    if isinstance(x,float): raise TypeError("Binary float forbidden: use rational or decimal string")
    return Q(x)

def exp_neg(x,M=96):
    """Rational interval for exp(-x), x>=0, via inverse positive Taylor."""
    x=rat(x)
    assert x>=0 and M>=0
    t=Q(1); s=t
    for j in range(1,M+1): t*=x/j; s+=t
    r=x/(M+2)
    if r>=1: raise ValueError("increase M")
    tail=t*x/(M+1)/(1-r)
    return 1/(s+tail),1/s

def kernel(rates,h=Q(1,250),M=64,E=96):
    """Closed interval for inverse Laplace of product of (z+rate)^(-1)."""
    rates=tuple(sorted(map(rat,rates))); h=rat(h)
    if not rates or rates[0]<0 or h<0 or M<0: raise ValueError("nonnegative rates/time, one or more rates required")
    d=len(rates)-1; L=rates[-1]
    # Work with dimensionless h*(L-rate). Ascending update exactly multiplies
    # generating series by (1-a_i t)^(-1) modulo t^(M+1).
    H=[Q(1)]+[Q(0)]*M
    for v in rates:
        a=h*(L-v)
        for j in range(1,M+1): H[j]+=a*H[j-1]
    g=sum(H[j]/factorial(j+d) for j in range(M+1))
    x=h*(L-rates[0]); r=x/(M+2)
    if r>=1: raise ValueError("increase M")
    tail=x**(M+1)/factorial(M+1)/(1-r)/factorial(d)
    lo,hi=exp_neg(L*h,E)
    return lo*h**d*g,hi*h**d*(g+tail)

def interval_sum(rows,h=Q(1,250),M=64,E=96,details=False):
    """Group signed exact (or interval) amplitudes before kernel pricing.
    Schema rows: {"rates":["1/2","2"],"amplitude":"-3"} or amplitude:["lo","hi"].
    Unknown/correlated amplitude bounds treated conservatively as independent.
    """
    combined=defaultdict(lambda:[Q(0),Q(0)])
    for row in rows:
        key=tuple(sorted(map(rat,row["rates"])))
        x=row["amplitude"]
        a,b=map(rat,x) if isinstance(x,list) else (rat(x),rat(x))
        if a>b: raise ValueError("reversed amplitude interval")
        combined[key][0]+=a; combined[key][1]+=b
    out=[Q(0),Q(0)]; center=[Q(0),Q(0)]; coeff_fee=Q(0)
    for rates,(a,b) in combined.items():
        if a==b==0:continue
        l,u=kernel(rates,h,M,E)
        prod=[a*l,a*u,b*l,b*u]
        out[0]+=min(prod); out[1]+=max(prod)
        c=(a+b)/2; center[0]+=min(c*l,c*u); center[1]+=max(c*l,c*u)
        coeff_fee+=(b-a)/2*u
    if details: return tuple(out),len(combined),tuple(center),coeff_fee
    return tuple(out),len(combined)

def outward_decimal(q,places=32,upper=False):
    z=q*10**places
    n=-((-z.numerator)//z.denominator) if upper else z.numerator//z.denominator
    sign='-' if n<0 else ''; n=abs(n)
    return f"{sign}{n//10**places}.{n%10**places:0{places}d}"

def output(i):
    return {"lower":str(i[0]),"upper":str(i[1]),"decimal_outward":[outward_decimal(i[0]),outward_decimal(i[1],upper=True)]}

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument("ledger",help="JSON {rows:[...], h:'1/250'}; amplitudes must include all scalar factors")
    p.add_argument("--M",type=int,default=64);p.add_argument("--E",type=int,default=96)
    args=p.parse_args()
    doc=json.load(open(args.ledger));m,h,c,f=interval_sum(doc["rows"],doc.get("h","1/250"),args.M,args.E,details=True)
    print(json.dumps({"ordinary_scalar_interval":output(m),"mid_amplitude_kernel_interval":output(c),"amplitude_rounding_halfwidth_upper":outward_decimal(f,48,True),"groups":h,"input_rows":len(doc["rows"]),"M":args.M,"E":args.E,"propagation_tail":"UNPAID separate","actual_static_score_transfer":"UNPAID separate"},indent=2))
