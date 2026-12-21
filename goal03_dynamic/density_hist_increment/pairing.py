"""Produce reduced two-fiber contraction bounds for F=|A|^2/2."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_energy'))
from rotated import refine,inner,graphs,M,fac
def tag(c,s):return c+str(s)
def run(c,s,api):
    _,Q,v,lo=refine.kernel(api,c,s)
    costs=inner(Q,((0,1,2),(1,1,1)))
    S=10**32
    return [[i,j,k,int(M.ur(x,S)*S)]for (i,j,k),x in sorted(costs.items())if j>=i]
if __name__=='__main__':
    with refine.tool() as api:
        for c in (sys.argv[1]if len(sys.argv)>1 else 'AB'):
            for s in (1,-1):
                v=run(c,s,api)
                print(c,s,len(v),flush=True)
                p=here/(tag(c,s)+'.json')
                if p.is_file():assert json.loads(p.read_bytes())==v
                elif '--save'in sys.argv:
                    with p.open('x')as f:json.dump(v,f);f.write('\n')
