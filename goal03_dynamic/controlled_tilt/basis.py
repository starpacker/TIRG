"""Physical camera prices updated on the single stationary Stein coupling."""
from fractions import Fraction as F
from pathlib import Path
from functools import cache
import json,sys
here=Path(__file__).resolve().parent
for f in ['tilted','damped']:sys.path.insert(0,str(here.parent/f))
import prices as d
import install
assert d.here==here.parent/'damped' and install.here==here.parent/'tilted'
assert d.angles is install.a
up,txt,sensor,sharp,mom=d.up,d.txt,d.sensor,d.sharp,d.mom

def install_tilt():
    a=install.set_angles()
    d.install()
    for r,row in a.inputs.items():
        p=int(r)
        sharp.S0[p]=min(sharp.S0[p],F(row['s']))
        sharp.mixed[p][0]=sharp.S0[p]**p
        for key,vals in row['steps'].items():
            j=int(key)
            sharp.mixed[p][j]=min(sharp.mixed[p][j],F(vals['moment']))
            sharp.grad[p][j-1]=min(sharp.grad[p][j-1],F(vals['gradient']))
        sharp.B[p]=min(sharp.B[p],sharp.grad[p][p//2-1],sharp.grad[p][0])
        sharp.W[p]=min(sharp.W[p],up(sharp.mixed[p][p//2],p),up(sharp.B[p]/9,p))
        sharp.sqrtT[p]=up(sharp.B[p]*81**(p//2-1),p)
    assert all((mod.B is sharp.B and mod.mixed is sharp.mixed and mod.grad is sharp.grad)
               for mod in (d.linear,sensor))
    d.install=lambda:None

def run():
    install_tilt()
    return d.run()
if __name__=='__main__':print(json.dumps(run(),indent=1))
