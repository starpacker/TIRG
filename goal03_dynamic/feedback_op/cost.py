"""Assemble the three terms at the true physical marginal."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
import json
here=Path(__file__).resolve().parent
def show(x):
    y=ceil(x*10**13)
    return str(y//10**13)+'.'+str(y%10**13).zfill(13)
def read(t):return json.loads((here/t).read_bytes())
def run():
    g=read('../feedback/flow_moments.json')
    l=read('linear.json')
    q=read('quadratic.json')['price']
    res={}
    for p,v in g['cost'].items():
        y=v['gaussian']
        z=l[p]['upper']
        u=q[p]['upper']
        assert F(z)<=F(v['linear']) and F(u)<=F(v['quadratic'])
        res[p]=dict(gaussian=y,linear=z,quadratic=u,upper=show(F(y)+F(z)+F(u)))
    return dict(gaussian_coef=g['gaussian_coef'],cost=res)
if __name__=='__main__':print(json.dumps(run(),indent=1))
