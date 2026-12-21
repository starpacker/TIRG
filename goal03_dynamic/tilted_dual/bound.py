"""Uniform b-independent drift prices on the 344 original signed kernel rows."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
import json,sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'tilted'))
from fields import module
from install import load

assert __debug__
def minimum(x,y):
    return str(min(F(x),F(y)))

def install():
    u=module('late_dual/bound')
    for f in (u.price,u.drift,u.boundary,u.grouped,u.D4,u.DD,u.X):
        assert not f.cache_info().currsize
    u.data=load('tilted/prices')
    u.static=load('tilted_dual/prepared')
    u.matrix=u.static['fields']
    u.columns=load('tilted_jac/checked')['upper']
    u.early=load('tilted/early')
    for k,v in load('tilted/single').items():
        row=u.angular[k]
        row['rms']=[minimum(x,y) for x,y in zip(row['rms'],v,strict=True)]
    for key,v in load('tilted/force').items():
        kind,name,t=key[0],key[1:-1],int(key[-1])
        if kind=='4':
            r=u.force['high'][u.K[name]]['4']
            r[t]=minimum(r[t],v['upper'])
        else:
            r=u.force[{'2':'two','3':'one'}[kind]][name][t]
            r['upper']=minimum(r['upper'],v['upper'])
    return u

def fixed_triangles(info):
    sys.path.insert(0,str(here.parent/'collapse'))
    import second as tri
    table=tri.faces(tri.pieces()[0])
    total={}
    mutable=0
    for n,t in enumerate(info):
        if t['kind']=='middle':continue
        if all(a<0 for _,a in t['rem']) and t['x']<3:
            mutable+=1
            continue
        hx=t['kind']=='x_high'
        key=t['pair'],tuple(map(tuple,t['rem'])),t['x'],t['t'],hx
        c,d,err=tri.coefficients(table[key])
        N=tri.N
        assert len(c)==(N+1)*(N+2)//2
        def rho(index):
            i,j=index
            return F(i+1+(0 if hx else j+1),N+3)
        variation=(F(sum(map(abs,c.values())),d*len(c))+err)/2
        assert variation<=F(t['variation'][1])
        upper=(sum(abs(v)*rho(k) for k,v in c.items())/(d*len(c))+err)/2
        total[n]=upper/variation
    assert mutable==45
    return total

def run():
    u=install()
    info=load('collapse/two')['rows']
    weights=fixed_triangles(info)
    prior=load('late_dual/bound')['rows']
    result=[]
    for n,t in enumerate(info):
        val=sum(u.average(t))
        if n in weights:
            e=weights[n]
            assert 0<=e<=1
            val=(1-e)*sum(u.process(t,w=F()))+e*val
        v=min(F(u.data['pairs'][n]['drift']),F(prior[n]['upper']),val)
        j=ceil(v*10**20)
        result.append(f'{j//10**20}.{j%10**20:020d}')
        assert F(result[-1])<=F(u.data['pairs'][n]['drift'])
    assert len(result)==344
    return result

if __name__=='__main__':print(json.dumps(run(),indent=1))
