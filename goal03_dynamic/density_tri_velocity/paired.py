"""Cauchy lower bound on the measured central-difference conditional mean."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_tri_variance'))
import sensor
def read(name):return json.loads((here.parent/(name+'.json')).read_bytes())
def lower(x):
    assert x>=0
    b=10**24;n=int(x*b)
    return str(n//b)+'.'+str(n%b).zfill(24)
def upper(x):return lower(F(ceil(x*10**24),10**24))
def denominator():
    marked=read('density_tri_visible/marked')
    alpha=[F(x)for x in marked['factors']]
    s=sensor.s
    w={}
    c=F()
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        v=alpha[i]**2/2
        c+=v*s[j]*s[k]
        for a,b in ((j,k),(k,j)):
            word=tuple(int(l==a)for l in range(3))
            w[word]=w.get(word,F())+v*s[b]
    noise=sensor.supported(w)+c
    clean=F(read('density_tri_visible/checked')['J2']['limits'][1])
    return clean,noise
def certificate():
    h=F('0.004')
    a=[F(x)for x in read('density_tri_visible/marked')['factors']]
    p=read('density_tri_velocity/price')
    r=read('density_tri_reverse/checked')['channels']
    assert p['gain']==2
    shifts=[]
    for i,k in enumerate(('9','18','45')):
        x=p['terms'][i];y=r[k]
        assert x['a']==y['alpha'] and x['b']==y['beta']
        shifts.append(F(y['integral'])*abs(a[i])/(2*h))
    loss=sum(shifts)
    cost=[p['gain']*F(v)/10**6 for v in p['static']]
    val=cost[0]-loss;assert val>0
    clean,noise=denominator()
    return dict(base=[lower(cost[0]),upper(cost[1])],double=[upper(y)for y in shifts],
              loss=upper(loss),pair_limits=[lower(val),upper(cost[1]+loss)],
              clean=upper(clean),noise=upper(noise),denominator=upper(clean+noise),
              noise_free_lower=lower(val**2/clean),lower=lower(val**2/(clean+noise)))
if __name__=='__main__':
    res=certificate()
    print(json.dumps(res,indent=1))
    if '--store'in sys.argv:
        with (here/'checked.json').open('x')as f:json.dump(res,f,indent=1);f.write('\n')
    else:assert res==read('density_tri_velocity/checked')
