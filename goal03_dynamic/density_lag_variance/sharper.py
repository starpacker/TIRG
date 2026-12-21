"""Sharpen the intra-edge martingale term using a monotone pointwise majorant."""
from interval import *
def weight(rate):
    # Cumulative average under the increasing reference exp(lambda r)
    lam=2*(beta-alpha)
    assert 0<lam<rate<lam+rate
    # (1-J_{lam+b}/J_lam) / (1-exp(-b h))
    lo=(1-exp((rate+lam)*h)[1])/(rate+lam)
    return (1-lo/J(lam))/(1-exp(rate*h)[1])
def upgrade():
    first=json.loads((folder/'checked.json').read_bytes())
    m0=R(first['martingale'])
    p,x,y=old.drift_new()
    d=2*(x*root(m0*weight(alpha))+y*root(m0*weight(beta)))
    assert d<R(first['within'])
    z=m0+d+(p+x+y)**2
    n=(z+3*R(first['cross']))/4+R(first['conditional_noise'])
    return dict(w1=out(weight(alpha)),w2=out(weight(beta)),intra=out(d),one=out(z),M2=out(n),sum_M2=out(16*n))
if __name__=='__main__':
    z=upgrade()
    print(json.dumps(z,indent=1))
    f=folder/'sharper.json'
    if '--write'in sys.argv:
        with f.open('x')as fp:json.dump(z,fp,indent=1);fp.write('\n')
    else:assert json.loads(f.read_bytes())==z
