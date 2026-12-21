"""A comparison-law witness constrained only by the a_tri radial and angular inputs."""
from fractions import Fraction as F
from math import factorial as fac,comb
from pathlib import Path
from itertools import product
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'a_tri'))
import bound as old
assert __debug__ and old.here==here.parent/'a_tri'

def interval(x):
    def show(k):return f'{k//10**14}.{k%10**14:014d}'
    return [show(x*10**14//1),show(-((-x*10**14)//1))]

def expneg(z):
    v=sum(F(z**i,fac(i)) for i in range(71))
    err=F(z**71,fac(71))*F(72,72-z)
    assert 0<z<72
    return 1/(v+err),1/v
def calc(K=45,n=6):
    # Opposite pairs in one cubic orbit, raised by a uniform radial shift.
    modes=[v for v in product(range(-3,4),repeat=3) if 9*sum(x*x for x in v)==K]
    assert len({tuple(sorted(map(abs,v)))for v in modes})==1
    assert len(modes)==24
    M=12
    a=F(7,10)
    q=K+F(2974,1000)
    L0,H0=expneg(12)
    L1,H1=expneg(13)
    low,high=[F(7,8)*u for u in [L0-H1,H0-L1]]
    tests={}
    for p in range(2,15,2):
        data=old.A.inputs[str(p)]
        caps=[F(data['s'])**p]
        for v in data['steps'].values():caps.extend([F(v['moment']),F(v['gradient'])/K])
        for *_,s,t in old.A.planes[str(p)]:caps.append(1/(1/F(s)+K/F(t)))
        assert high*a**p<min(caps)
        tests[str(p)]={'tests':len(caps),'shift_upper':interval(high*a**p),'min_cap':interval(min(caps))}
    c=[F((-1)**j*comb(n,j),fac(j))for j in range(n+1)]
    assert sum(v*fac(j) for j,v in enumerate(c))==0
    assert sum(v*w*fac(j+i) for j,v in enumerate(c)for i,w in enumerate(c))==1
    assert F(346,100)**2<12 and F(489,100)**2<q/2
    assert (F(346,100)+a*F(489,100))**2>47
    # Expand about the lower end for the shifted and original annuli.
    def shifted(t):
        return [sum(c[i]*comb(i,j)*t**(i-j) for i in range(j,n+1))for j in range(n+1)]
    u=shifted(47)
    assert min(u)>0
    original=sum(map(abs,shifted(12)))
    delta=u[0]-original
    assert delta>0 and F('3.465')**2>M
    witness=low*delta/F('3.465')
    assert witness>6
    form=json.loads((here.parent/'density_select'/'refitted.json').read_bytes())
    assert witness*F(form['rms'])>F(form['margin_lower'])
    return dict(probability=[interval(low)[0],interval(high)[1]],constraints=tests,
           shifted_laguerre_floor=interval(u[0]),unshifted_abs_cap=interval(original),
           degree12_projected_norm_lower=interval(witness),uses_stationary_equations=False)
if __name__=='__main__':
    data=calc()
    path=here/'checked.json'
    if '--write' in sys.argv:
        with path.open('x',encoding='utf8',newline='\n') as f:json.dump(data,f,indent=1)
    assert data==json.loads(path.read_bytes())
    print('Comparison witness verified:',data['degree12_projected_norm_lower'][0])
