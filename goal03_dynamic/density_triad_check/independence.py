"""Check that no auxiliary sampling credit is used for the remaining dynamic price."""
import json,sys
from fractions import Fraction as F
from pathlib import Path
from math import isqrt,ceil
place=Path(__file__).resolve().parent
def read(name):return json.loads((place.parent/(name+'.json')).read_bytes())
def root(v):return F(isqrt(ceil(v*10**80)-1)+1,10**40)
def fmt(v):
    s=str(ceil(v*10**18)).zfill(19)
    return s[:-18]+'.'+s[-18:]
def bound():
    g=read('density_multiplier_t/inputs')
    g2=F(read('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])
    p=read('density_current_delta/price2')
    norm=read('density_outer/combined')['normalization']
    sigma=F(norm['sigma'])
    N=(F(p['J_plus_coefficient_N'])-F(norm['constant']))/F(p['coefficient'])
    tau=root(g2+sigma*root(F(g['variance'])))
    A,B,_,G=[list(map(F,v)) for v in read('density_multiplier_t/checked')['units']]
    s=F();a=F();m=F()
    for i,(K,n,key)in enumerate([(9,6,'(0, 0, 1)'),(45,24,'(0, 1, 2)'),(18,12,'(0, 1, 1)')]):
        xi=4*K/(K+F('2.974'))**2
        s+=A[i]**2/(n*xi)
        a+=(A[i]**2+sigma*B[i]**2)/n
        m+=A[i]*F(g['moments'][key]['2'])+sigma*G[i]
    total=root(N*s)+tau*root(a)/2+m/2
    old=F(read('density_current_delta/account2')['history'])
    assert total<=old and old-total<F(1,10**16)
    return dict(N=fmt(N),current=fmt(root(N*s)),ball=fmt(tau*root(a)/2),explicit=fmt(m/2),history=fmt(total))
def coverage():
    # Confirm the 13 physical inputs and that the older static polynomial has no overlap.
    from audit import inputs,D
    src=inputs(True)
    sys.path.insert(0,str(place.parent/'density_overlap'))
    from source import selection
    old,controls=selection()
    assert not set(old)&set(src)
    assert len(old)==11655 and len(controls)==9010
    cert=read('static_bridge/cert')
    tags=0
    for j in ('T1','T2','H0','H1','H2','H3','H4'):
        vals=tuple(map(F,cert[j]))
        assert sum(lo==vals[0] and hi==vals[1] for lo,hi in old.values())==1
        tags+=1
    low={k.hex()for k in src}|{k.hex()for k in old if len(k)<=5}
    # The missing pure zero cubic is impossible by momentum and degree.
    from audit import operator
    from itertools import combinations
    H=operator()[1]
    assert set(k.hex()for k in H)-low=={'3d3d3d'} and len(low)==11592
    legs=((1,0,0),(1,2,0),(-1,-1,0),(-1,-1,0))
    assert all(any(sum(x[j]for x in subset)for j in range(3)) for n in (1,2,3)for subset in combinations(legs,n))
    return dict(new_inputs=len(src),old_inputs=len(old),old_controls=len(controls),other_seven=tags,low_orbits=len(low),structural_zero="3d3d3d")
if __name__=='__main__':
    ans=dict(dynamic=bound(),partition=coverage())
    print(ans)
    p=place/'independence.json'
    if '--write'in sys.argv:
        with p.open('x',encoding='ascii') as h:json.dump(ans,h,indent=1);h.write('\n')
    else:assert json.loads(p.read_bytes())==ans
