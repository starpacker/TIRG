"""Independent arithmetic checks on the combined form and low-order center."""
from pathlib import Path
from decimal import Decimal as D,getcontext
import json,gzip
from math import factorial
from collections import Counter
getcontext().prec=65
here=Path(__file__).resolve().parent
def read(key):
    f=here.parent/(key+'.json')
    if f.is_file():return json.loads(f.read_bytes())
    return json.loads(gzip.decompress((here.parent/(key+'.json.gz')).read_bytes()))
def dec(s):
    if '/'not in s:return D(s)
    a,b=s.split('/')
    return D(a)/D(b)
def mass():
    tag='density_hist_radius/357'
    h=read(tag)
    f=read(tag+'_forms')
    v=[D(1)]+[D(i)/10**12 for i in h['point']]
    assert f['k']==h['k']and dec(f['d'])==144*dec(h['k'])-D('43.27802432937124')>0
    # Recompute the direct value from both triangles, use the stated
    # inverse residual bound and the coarse spectral floor separately.
    cost=sum(x*y*dec(f['matrix'][i][j]) for i,x in enumerate(v)for j,y in enumerate(v))
    assert D(h['raw'])-D('1e-18')<=cost<=D(h['raw'])
    shift=(D(h['quadratic']).sqrt()+D(8192).sqrt()*D(h['residual']))**2
    assert ((cost+shift)/(4*dec(f['k'])*dec(f['d']))).sqrt()<D('.3455263')
    z=read('density_mark_center/mass')
    assert z['k']==f['k']
    return D(h['error'])
def physical():
    from itertools import product
    q=[D('2.974')+9*sum(a*a for a in p)for p in product(range(-3,4),repeat=3)if sum(a*a for a in p)<=9]
    # g is in the divided-power convention on every oriented word.
    g={h:D(round(v*10**12))/10**12 for h,_,v in read('density_adjoint4/g')}
    def term(h,l,x):
        y=bytes.fromhex(h)
        d=D(1)
        for i in y:d*=q[i]
        return g.get(h,D())*4*x/(10**18*d.sqrt())
    result=read('density_hist_radius/price357')
    alpha=mass()
    for k in 'AB':
        for dr,t in [('plus','1'),('minus','-1')]:
            row=result[k][dr]
            data=read('density_hist_control/'+k+t)
            a=D(read('density_hist_hs/moments')[k][dr]['fourth'])
            p=a+sum(term(h,l,x) for h,l,x,e in data)
            # γgLψ=<R,ψ> from the separately constructed adjoint residual.
            R=read('density_adjoint4/fixed')['table']
            ss=0
            for h,c in row['trial'].items():
                y=bytes.fromhex(h)
                d=D(1)
                for i in y:d*=q[i]
                for w in Counter(y).values():d/=factorial(w)
                ss+=(D(c)/10**15)**2/d
            eps=(ss*sum(D(R[str(i)]['sum2'])for i in range(1,4))).sqrt()
            assert abs(p-D(row['center']))<eps+D('1e-19')
            z=sum(map(D,row['low']))+D(row['high'])
            hi=D(row['center'])+D(row['width'])+alpha*z.sqrt()
            assert abs(hi-D(row['matrix_rms'])**2)<D('1e-19')
            print(k,dr,round(p,11),round(eps,11),round(hi,11))
if __name__=='__main__':physical()
