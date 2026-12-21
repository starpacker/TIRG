"""Move the physical-camera control prices to the same burn_stein coupling."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import comb,ceil,prod
import sys,json
assert __debug__
here=Path(__file__).resolve().parent
for k in ['strong_angular','sensor_row','strong_control','feedback_op']:
    sys.path.insert(0,str(here.parent/k))
import moments as mom
import improve as sensor
import angles
import sharp
import linear
from sharp import up,read,K,S,q,b,o
assert Path(mom.__file__).parent==here.parent/'strong_control'
assert Path(sensor.__file__).parent==here.parent/'sensor_row'
def txt(x):
    n=ceil(x*10**14)
    return f'{n//10**14}.{n%10**14:014d}'
def install():
    assert mom.B is sharp.B and mom.lin is linear
    for m in [linear,sensor]:
        assert m.B is sharp.B and m.S0 is sharp.S0 and m.W is sharp.W
    for j,row in read('burn_stein/transfer.json').items():
        p=int(j)
        sharp.S0[p]=min(sharp.S0[p],F(row['s']))
        sharp.W[p]=min(sharp.W[p],F(row['w']))
        sharp.mixed[p][0]=sharp.S0[p]**p
        for r,v in row['steps'].items():
            k=int(r)
            sharp.mixed[p][k]=min(sharp.mixed[p][k],F(v['moment']))
            sharp.grad[p][k-1]=min(sharp.grad[p][k-1],F(v['gradient']))
        sharp.B[p]=min(sharp.B[p],sharp.grad[p][p//2-1],sharp.grad[p][0])
        sharp.sqrtT[p]=up(sharp.B[p]*81**(p//2-1),p)
    sensor.orders=[4]
    sensor.joint.cache_clear()
    pure=sensor.joint
    @cache
    def joint(p,i,r):
        if r>14:return pure(p,i,r)
        return min(pure(p,i,r),angles.mixed(r,0,F(i,p),0,1-F(i,p)))
    sensor.joint=joint

def full(p,keep=None):
    assert p in [4,6]
    src=read('feedback_op/cost.json')['cost'][str(p)]
    l=read('feedback_op/linear.json')[str(p)]
    t=read('feedback_op/quadratic.json')['price'][str(p)]
    alpha=F(t['diag'])
    beta=F(t['offdiag2'])
    mixed=2*max(abs(mom.U(o,i)) for i in S)*angles.mixed(2*p,0,1,0,1)
    quad=up(alpha*alpha+beta)*up(sharp.B[2*p],p)+mixed
    r=l['r']
    d=linear.dir_moment(r,r,F('.02'))
    if p==4:d=up(d*d*linear.dir_moment(r,4,F('.02')),3)
    lin=F(l['matrix'])*d
    g=F(src['gaussian'])
    if keep is not None:
        a,d=keep
        g=up(g**p-a**(p//2)+d**(p//2),p)
    return txt(g+min(F(src['linear']),lin)+min(F(src['quadratic']),quad))

def run():
    install()
    ans={}
    var=sum(1/q(i) for i in S)
    sq={k:sum(2*mom.U(i,j)**2/(q(i)*q(j)) for i,j in mom.pairs[k]) for k in S}
    total=sum(sq.values())
    def field(p):
        gauss=sum(comb(p,2*j)*b**(p-2*j)*var**j*prod(range(1,2*j,2)) for j in range(p//2+1))
        return up(gauss,p)+sharp.S0[p]+up(122,4)*sharp.W[p]
    for key in 'AB':
        base=read('sensor_row/price.json')[key]
        geom=F(base['geom'])
        v=sensor.cost(key)['price'][4]
        u=mom.projected(list(map(tuple,base['visible'])))
        O=set(map(tuple,base['visible']))
        def rates(keep):
            U4,U6=map(F,[full(4,keep),full(6,keep)])
            A=F(v['upper'])*U4
            coeff=min(field(p)*up(U4**(2*(p-6))*U6**12,p) for p in range(6,15,2))
            B=geom*(up(123,4)*coeff+F('3.24')*U4**2)
            C=F(2,3)*geom*up(123)*U6**3
            return dict(U4=txt(U4),U6=txt(U6),gaussian_mean=txt(total if keep is None else keep[1]),
                        rates=list(map(txt,(A,B,C))))
        frozen=sum(t for k,t in sq.items() if k not in O)
        damp=sum(t*83/(83+F('.66871')*K(k)) for k,t in sq.items() if k not in O)
        ans[key]=dict(sensor=v,visible=u,full=rates(None),hidden=rates((total,frozen)),
                      weighted=rates((total,damp)))
    return ans
if __name__=='__main__':print(json.dumps(run(),indent=2))
