"""Propagate radial and angular supports to mixed displacement powers."""
from pathlib import Path
import json,sys
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'burn_stein'))
import transfer as tr
c=tr.c
def load(s):return json.loads((here.parent/(s+'.json')).read_bytes())
def run():
    old=load('burn_stein/transfer')
    improved=load('tilted/checked')
    def noise(p):
        z=F(improved['set4']['values'][str(p)][0])
        assert z<=F(c.sign[str(p)]['HS'])
        return z*z+(p-2)*min(F(c.sign[str(p)]['op']),F(c.op[str(p)]['op']))**2
    c.noise=noise
    costs={int(j):F(v['R']) for j,v in tr.prior_m['extended'].items()}
    data={}
    for p in range(4,16,2):
        k=str(p)
        planes=improved[k]['rows']
        prices=old[k]
        y=min(F(prices['steps']['1']['gradient']),min(F(z[4]) for z in planes))
        costs[p]=y/9
        s=min(F(prices['s']),c.up(min(F(z[3]) for z in planes),p))
        data[p]=dict(s=c.show(s),steps={'1':dict(gradient=c.show(y),moment=c.show(y/9))})
    for p in data:
        y=costs[p]
        rad=[(F(1),9*tr.alpha,c.noise(p),('diagonal',))]
        var=list(c.candidates(p,'perp'))
        for j in range(2,p//2+1):
            env=c.envelope(p,j,costs)
            r=old[str(p)]['steps'][str(j)]
            z,item=c.certify(p,j,y,rad,var,env)
            z=min(z,F(r['moment']))
            v=min(F(r['gradient']),F(data[p]['steps'][str(j-1)]['gradient']))
            g={}
            if z<y:
                g=tr.certify_gradient(p,j,y,z,rad,var,env)
                v=min(v,F(g['bound']))
            y=min(y,z,v/9)
            data[p]['steps'][str(j)]=dict(moment=c.show(y),gradient=c.show(v),trial=item,gradient_trial=g)
        data[p]['w']=c.show(c.up(y,p))
    return data
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
