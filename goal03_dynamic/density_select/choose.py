"""Adaptive deterministic stationary corrections for the fixed 80-orbit projection."""
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import factorial,prod,isqrt
from heapq import nlargest
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'cubic_control'))
import quick as c
assert c.here==here.parent/'cubic_control' and __debug__
j=c.j
U=10**25
read=c.read
def floor_int(x):
    assert x.denominator==1
    return x.numerator
def initial():
    cols,coeff=c.assemble_input()
    data=read('density_flow/directions')['current']['direction']
    assert len(cols)==len(data)==102
    control={h:floor_int(F(v)*U) for h,v in zip(cols,data)}
    raw=defaultdict(int)
    for h,(x,y) in coeff.items():
        raw[h]=floor_int(x*U*10**6)
    for h,v in control.items():add(raw,h,v)
    return raw,control,coeff
def add(raw,h,v):
    for t,u in c.column(h).items():raw[t]+=(v*u)//c.B
def energy(h,v):
    # Hypothesis for a trial update, final verification uses integer square roots.
    d=c.orbit(h)*prod(c.q[i] for i in h)*c.rate(h)
    return v*v*c.mul(h)*500**(len(h)+1)/(U*U*d)
def trial(raw,control,cap):
    rank=((energy(h,v),h) for h,v in raw.items() if h and h not in control)
    picked=nlargest(cap,rank)
    return {h:round(F(raw[h]*500,c.rate(h))) for v,h in picked}
def prepare(cap=240):
    raw,control,coeff=initial()
    extra=trial(raw,control,cap)
    return [[h.hex(),str(x)] for h,x in extra.items()]
if __name__=='__main__':print(json.dumps(prepare(),indent=1))
