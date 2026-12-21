"""Static angular supports for the *new* Gaussian coupling exclusively."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
sys.path.insert(0,str(here.parent/'six_j'))
from goal03_dynamic.six_static2 import check as sc
from goal03_dynamic.six_static import check as old
import cubic_cost as c
import check as jc

def read(x):return json.loads((here.parent/(x+'.json')).read_bytes())

proofs=[read('stein/transfer'),read('stein_diss/block')]

def item(r,name):
    return min(F(v[str(r)][name]['upper']) for v in proofs)

def price(r):
    assert r in range(2,15,2)
    return item(r,'root')**int(r),item(r,'0'),F(0)

# The imported formulas only require one radius and one gradient price per r.
orders=list(map(F,range(2,15,2)))
c.orders=orders
c.costs=jc.costs=sc.costs=price
def groups():
    from itertools import product
    from collections import defaultdict
    out=defaultdict(list)
    for i,u,v,w in product(range(7),range(2),range(3),range(2)):
        m=i+u+v+w
        if m==0:continue
        slot=''.join(map(str,(i,u,v,w)))
        vals=[]
        for r in orders:
            if r<=m and (r!=m or m!=10):continue
            C,a,h=sc.monomial(slot,r)
            S,B,e=price(r)
            j=m-i
            x=min(F(j),2*a)
            charge=sc.power(B,x/2)*sc.power(S,a-x/2)
            if j:
                for k,y in zip((9,18,45),(u,v,w)):
                    if y:charge*=sc.power(F(y,j),F(y,2))*sc.power(F(1,k),F(y,2)*x/j)
            if m>x:
                charge*=sc.power(i/(F(m)-x),F(i,2))*sc.power((j-x)/(m-x),(j-x)/2)
            vals.append((C*charge,r,C))
        _,r,C=min(vals)
        out[r].append((slot,C))
    assert sum(map(len,out.values()))==83
    return out

def run():
    params=read('orbit_new/params')
    result={}
    for r,data in groups().items():
        names=[x for x,y in data]
        if all(k[1:]=='000' for k in names):
            A=price(r)[0]
            q=sum(y*sc.power(A,F(int(x[0]))/r) for x,y in data)
            result[str(r)]=dict(upper=sc.out(q))
        else:
            result[str(r)]=sc.check_block(r,params['static'][str(r)],names)
    values=dict(static=dict(upper=sc.out(sum(F(t['upper']) for t in result.values())),groups=result))
    for j in range(3):
        for L in (6,8):
            name='adc'[j]+str(L)
            base,t=c.table(j,L)
            assert sum(map(len,t.values()))==(L+1)*(27 if j==1 else 15)-1
            fees={str(r):jc.group(r,q,j,params[name]) for r,q in t.items()}
            values[name]=dict(upper=sc.out(base+sum(F(v['upper']) for v in fees.values())),groups=fees)
    return values

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
