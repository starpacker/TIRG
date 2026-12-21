"""Rational upper bounds on central-cubic explicit flux and quartic correction moments."""
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_prefix'))
import flux
F=flux.F;ur=flux.ur
from math import factorial as fac,comb,perm
from itertools import product
from collections import Counter
def read(k):return json.loads((here.parent/k).with_suffix('.json').read_bytes())
def fmt(v):return flux.fmt(v)
def center():
    sigma=F(read('density_mark_center/mass_checked')['sigma'])
    assert sigma==F(read('density_prefix/tail')['sigma'])
    return sigma
def split(D):
    dims=(2,4)
    dot={}
    for d,e in product(dims,repeat=2):
        for t in range(min(d,e)+1):
            dot[d,e,t]=sum(x*D[e][t].get(p,0) for p,x in D[d][t].items())
    mass=Counter()
    for l,w,x,y,u,v in product(range(5),repeat=6):
        a,b,c,d=l+w+x,l+y+u,w+y+v,x+u+v
        if any(j not in dims for j in (a,b,c,d)):continue
        m=fac(a)*fac(b)*fac(c)*fac(d)//(fac(l)*fac(w)*fac(x)*fac(y)*fac(u)*fac(v))
        z=min(dot[a,b,l]*dot[c,d,v],dot[a,c,w]*dot[b,d,u],dot[a,d,x]*dot[b,c,y])
        mass[w+x+y+u]+=m*ur(z)
    return [mass[k]for k in range(9)]
def central():
    m,D=flux.kernels()
    prev=read('density_prefix/flux')
    assert fmt(m)==prev['mean']
    v2=sum(fac(i)*sum(z[0].values())for i,z in D.items())
    mass=split(D)
    assert fmt(v2)==prev['var']and fmt(sum(mass))==prev['m4']
    c4=sum(mass)
    c6=sixth(D,mass)
    c3=ur(v2*c4)+center()*ur(c6)
    return dict(centroid=fmt(m),square=[fmt(v)for v in mass],
                sixth=fmt(c6),third=fmt(c3))
def sixth(D,mass):
    assert set(D)=={2,4}
    A=[[F() for _ in range(9)]for _ in range(13)]
    for d,z in D.items():
        b=[F() for _ in range(9)]
        for n in range(9):
            b[n]=fac(d)*sum(z[0].values())+(b[n-d] if n>=d else F())
            for a in range(1,d):
                o=max(z[a].values())
                b[n]+=comb(d,a)**2*fac(a)*perm(n,d-a)*o
                k=n+d-2*a
                if n>=a:A[k][n]+=comb(d,a)*ur(perm(n,a)*perm(k,d-a)*o)
            A[n+d][n]+=ur(b[n])
            if n+d<=8:A[n][n+d]+=ur(b[n])
    v=[ur(x)for x in mass]
    nextv=[sum(a*y for a,y in zip(row,v))for row in A]
    return sum(z*z for z in nextv)
def correction():
    p=read('density_multiplier_t/inputs')
    levels=[F(x)for x in p['degree'].values()]
    assert list(p['degree'])==list(map(str,range(1,9)))
    m=F(read('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])
    V=[m*m]+levels
    h=[ur(x/fac(i))for i,x in enumerate(V)]
    g=Counter()
    for i,j in product(range(9),repeat=2):
        for r in range(min(i,j)+1):
            g[i+j-2*r]+=h[i]*h[j]*comb(i,r)*comb(j,r)*fac(r)
    fourth=sum(fac(i)*x*x for i,x in g.items())
    return dict(energy=fmt(sum(V)),fourth=fmt(fourth),
                mu4=fmt(sum(V)+center()*ur(fourth)))
def calculate():
    return dict(U=central(),xi=correction())
if __name__=='__main__':
    vals=calculate()
    print(json.dumps(vals,indent=1))
    p=here/'moments.json'
    if '--store' in sys.argv:
        with p.open('x') as f:json.dump(vals,f,indent=1);f.write('\n')
    else:assert vals==json.loads(p.read_bytes())
