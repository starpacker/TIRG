"""A necessary cost for local spectral Cauchy pricing, no sample input."""
from itertools import product
from fractions import Fraction as F
import json
m,b=F("2.974"),F(".824")
K=[9*k for x in product(range(-3,4),repeat=3) if (k:=sum(i*i for i in x))<=9]
d=len(K)
S=sum(1/(m+k) for k in K);T=d-m*S
assert d==123
# Uniform squared operator norm from gradient inputs to physical fields.
D=max(k/(m+k)**2 for k in K)
assert D==9/(m+9)**2
def proof(l=F(53,10),s=F(1),t=F(71)):
    h=l*l+s
    base=(m*((m-1)*(h-b*l)-m*b*(l-b)
         -(l**4+6*l*l*s+3*s*s-b*(l**3+3*l*s))/6)+(t-d)*(m-1-h/2))/2
    scalar=m*m/4*((l-b)**2+s*(1-S/s)**2)
    vector=t/(4*D)*(1-T/t)**2
    # Even with exact cancellation of the active term and free cost on
    # its auxiliary component, the remaining single-site bound fails.
    assert base>scalar+vector
    assert base>175
    return dict(value=base,scalar=scalar,vector=vector,D=D)
def interval(v):
    def show(k):return f'{k//10**12}.{k%10**12:012d}'
    return [show(v*10**12//1),show(-((-v*10**12)//1))]
if __name__=='__main__':
    print(json.dumps({k:interval(v) for k,v in proof().items()},indent=1))
