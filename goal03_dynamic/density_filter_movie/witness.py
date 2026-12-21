"""Real-law witness response cap from the predictable martingale part of the four-edge witness."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_phase_variance'))
import main as old
from power import *
def low(x):
    z=10**23;i=x*z//1
    assert i>0
    return f'{i//z}.{i%z:023d}'
def price():
    z=load('density_phase_variance/checked.json')['all']
    assert z==old.calculate(tuple(range(4)))
    m,L=old.mart()
    W=J(2*alpha)*g+J(2*beta)*C*H
    gap=R()
    for b,v in [(2*alpha,g),(2*beta,C*H)]:
        lo,hi=exp(b*h)
        gap+=v.gaussian()*(hi-lo)/b
    u=2*W.gaussian()-gap-m
    assert u>0
    p,r1,r2=old.drift_new()
    def rel(b):
        j=(1-exp(b*h)[1])/b
        return min(1,L*(h-j)/(j*b*u))
    t=4
    a=sum(root(R(i))*p+root(R(i)+rel(alpha))*r1+root(R(i)+rel(beta))*r2 for i in range(t))
    # lower bound by projection on the martingale component
    s0=root(u)-R(1,10**23)
    amp=s0/2-min(p+r1+r2,a/(2*t))
    assert amp>0
    # first and last c-noise and cross terms, conditioned upon the clean movie
    noisy=json.loads((folder.parents[1]/'goal03r4_next/baseline.json').read_bytes(),parse_float=R)['development']['camera_noise']
    la,ld,lc=[x-R('3e-18')for x in noisy]
    v=la*D**2+4*ld*(la+A)*D+2*ld**2*(la+A)
    floor=lc*(g+t*v).lower()/(t*t)
    assert floor>0
    m2=amp**2+floor
    mean_lo,mean_hi=map(R,load('density_phase_movie/checked.json')['mean'])
    return dict(one_martingale_lower=low(u),drift_projection_upper=out(a/(2*t)),all_clean_lower=low(amp**2),
                sensor_floor=low(floor),second_lower=low(m2),
                contribution_lower=low(2*mean_lo**2/R(z['M2'])),
                contribution_upper=out(2*mean_hi**2/m2))
if __name__=='__main__':
    data=price();print(json.dumps(data,indent=1))
    path=folder/'witness.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as fp:json.dump(data,fp,indent=2);fp.write('\n')
    else:assert json.loads(path.read_bytes())==data
