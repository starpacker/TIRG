"""Observable KL on the original stationary five-frame law using the fixed B weights."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_stationary'))
from assemble import dec,ratio,readfile
def total():
    static=readfile('density_tri_lag/exact')
    rev=readfile('density_tri_reverse/checked')
    m2=F(readfile('density_tri_variance/checked')['second'])
    old=readfile('density_phase_movie/latest')
    assert F(rev['micro'])>=sum(F(y['micro'])for y in rev['channels'].values())
    c,d=map(F,static['static'])
    q=F(rev['micro'])
    h=F(1,250)
    l,u=(c-q)*h/10**6,(d+q)*h/10**6
    assert 0<l<u and u**2<m2
    z=l*l/m2
    # Reversal-odd posterior Cauchy, then the nonnegative entropy series.
    bound=F(dec(2*(z+z*z/3+z**3/5),32,True))
    data=old['camera_KL_nats']
    a,b=[list(map(F,data[k]['I_0_ss']))for k in 'AB']
    prior=b[0]
    b[0]=bound
    assert prior<bound<b[1]
    def pair(v):return [dec(v[0],32,True),dec(v[1],32)]
    def diff(X,Y):return pair([X[0]-Y[1],X[1]-Y[0]])
    data['B']['I_0_ss']=pair(b)
    for tag,law in [('initial','I_0_start'),('direct','I_h_start')]:
        data['B'][tag]=diff(b,list(map(F,data['B'][law])))
    return dict(scope='conditional, single g=.02 three-dimensional development box, KL in nats',
       B_micro_over_h=pair((c-q,d+q)),B_mean=pair((l,u)),B_second=dec(m2,30),B_lower=dec(bound,32,True),
       B_gain_lower=dec(bound/prior,10,True),A_lower=dec(a[0],32,True),camera_KL_nats=data,
       ss_contrast=ratio(a,b),prior_ss=old['ss_contrast'],startup=old['startup'],
       risk_with_earlier_comparisons_only=old['risk_with_comparisons'],
       new_draws=0,gate_D=False,confirmation=False,reopen=False,status='INCONCLUSIVE')
if __name__=='__main__':
    ans=total()
    if (home/'movie.json').exists():assert ans==json.loads((home/'movie.json').read_bytes())
    print(json.dumps(ans,indent=1))
