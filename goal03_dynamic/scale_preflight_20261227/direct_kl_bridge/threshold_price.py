from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
here=Path(__file__).resolve().parent
d=F('0.000000180600531082287257')
T=F('.016')
scale=10**24
def root(x):
 z=isqrt(x*scale*scale//1);return F(z+(z*z<x*scale*scale),scale)
def cap_exp(x):
 # upper Taylor via geometric tail once j+2 > x
 from math import factorial as fac
 v=sum(x**j/fac(j)for j in range(32))
 return v+x**32/fac(32)/(1-x/33)
def fmt(x):
 z=-((-x*scale)//1);return f'{z//scale}.{z%scale:024d}'
out={}
for LH in (0,10,20,30,50):
 for LO in (0,5,10,20,30,50):
  beta=F(LO)*T*cap_exp(F(LH)*T)*root(F(1,3))
  ratio=(root(F(1,3))+beta*root(F(2,3)))**2 if beta<=root(F(2)) else 1+beta**2
  out[f'{LH},{LO}']=dict(beta=fmt(beta),relative_fee=fmt(min(F(1),ratio)),fee_nat=fmt(d*min(F(1),ratio)))
(here/'threshold_price.json').write_text(json.dumps(dict(scope='conditional model fee IF uniform model derivative bounds verified',rows=out),indent=2))
for k in ['0,0','0,10','10,10','20,20','30,30']:print(k,out[k])
