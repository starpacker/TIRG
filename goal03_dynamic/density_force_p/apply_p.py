"""A=3 price comparison after improving both drift and center moments."""
from creator import *
import pweight,fockbound
from tighter import circular
from math import prod
class Weighted(Move):
    def source(self,p,b,other):
        candidates=[]
        for r,l,v in pweight.holders(p,len(other)):
            c=fockbound.drift(b,r)
            if len(other):c*=prod(pweight.gamma(1.+.5*l)**(1./l)/sqrt(f.q(t))for t in other)
            candidates.append(c*self.norm(v)*np.exp(2*40.497*self.t/p))
        return np.min(candidates,axis=0)
def reprice_shift(ac,scalar):
    def at(p):
        orig=min(float(f.shift(ac.i,ac.s,ac.k,1/p,r)*(ac.norm(1./(1/p-len(ac.s)/r))@ac.N.w))for r in range(12,117,4)if 1/p-len(ac.s)/r>=.125)
        return min(orig,ac(p))
    values={t:at(1./(.5-1./t))for t in range(4,25,2)}
    return np.array([at(2.),values[4],min(v*float(scalar[str(t)])for t,v in values.items()),float(scalar['2'])])
def run():
    rows1={};rows2={}
    old=read(stage.parent/'density_multiplier_t'/'inputs.json')['moments']
    src=read(herep/'center.json')
    for tag,base,A in inputs():
        step=Weighted(A.i,A.s,A.k,A.E,A.weighted)
        label=str(tuple(sorted(map(abs,A.i))))
        y=reprice_shift(step,old[label])
        rows1[tag]=dict(new=y.tolist(),best=np.minimum(base,y).tolist())
        S=src[label]['moments']
        v=y.copy()
        v[2]=min(min(step(1./(.5-1/t)),min(float(f.shift(A.i,A.s,A.k,.5-1/t,r)*(step.norm(1./(.5-1/t-len(A.s)/r))@A.N.w))for r in range(12,117,4)if .5-1/t-len(A.s)/r>=.125))*S[str(t)]for t in range(4,25,2))
        rows2[tag]=dict(new=v.tolist(),best=np.minimum(base,v).tolist())
    a=show(rows1);b=show(rows2)
    print(a['best'],a['all'],b['best'],b['all'],flush=True)
    return dict(drift=a,combined=b)
if __name__=='__main__':
    data=run()
    p=herep/'apply.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=read(p)
        for k,v in data.items():np.testing.assert_allclose(v['all']['matrix'],old[k]['all']['matrix'],rtol=2e-7)
