"""Reprice the same negative norms once with the sharpened physical density energy."""
from edge import *
def low(z):return out(-rnd(-z,10**21))
def certificate(m2=None):
    src=load('density_tri_lag/exact')
    motion=F(load('density_tri_reverse/checked')['micro'])
    E=F(load('density_tri_velocity/energy')['energy'])
    assert 0<E<=F('28.216558312796938')
    cost=root(E*sum(F(x)**2 for x in src['negative']))
    loss=cost+motion+F(src['source'])+F(src['weight'])
    x,y=map(F,src['center'])
    lo=(x-loss)*h/10**6
    hi=(y+loss)*h/10**6
    if m2 is None:m2=F(load('density_tri_sharp/checked')['M2'])
    z=lo**2/m2
    assert 0<lo<hi and 0<z<1
    D=2*sum(z**n/(2*n-1)for n in range(1,6))
    return dict(E=out(E),negative_price=out(cost),motion=out(motion),lower_micro_over_h=low(x-loss),
                upper_micro_over_h=out(y+loss),mean_lower=low(lo),mean_upper=out(hi),M2=out(m2),KL_lower=low(D))
if __name__=='__main__':
    z=certificate()
    print(json.dumps(z,indent=1))
    path=folder/'bound.json'
    if '--write'in sys.argv:
        with path.open('x')as fp:json.dump(z,fp,indent=1);fp.write('\n')
    else:assert json.loads(path.read_bytes())==z
