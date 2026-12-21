"""Fix one feasible Gram family onto an integer grid and enforce exact identities."""
from propose import problem,setup
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import json
def generate(C=33):
    assert isinstance(C,int)
    t=30;scale=10**11
    solver,mats=problem(C,t)
    M=mats(solver())
    _,_,slots,_=setup()
    diff={};last={};vals=[]
    for j,(i,a,r,z,b,V,h,w) in enumerate(slots):
        cur=F(round(M[i][a,r]*scale),scale)
        goal=F(V,t) if h else F(V*C,4*t*t)
        vals.append(cur)
        diff[z]=diff.get(z,F())+b*(goal-cur)
        last[z]=(j,b)
    for z,(j,b) in last.items():vals[j]+=diff[z]/b
    den=lcm(*(x.denominator for x in vals))
    return dict(C=C,T=t,denominator=den,entries=[int(v*den) for v in vals])
if __name__=='__main__':
    data=generate()
    with Path(__file__).with_name('gram.json').open('x',encoding='utf8') as f:json.dump(data,f,separators=(',',':'))
