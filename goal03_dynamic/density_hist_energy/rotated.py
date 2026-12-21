from pathlib import Path
from fractions import Fraction as F
from math import prod,factorial as fac
from itertools import permutations,product
from collections import Counter
import sys,json,time
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_history_schmidt'))
import refine
M=refine.M
def decode(z):
    c=(z+16)%32-16
    b=((z-c)//32+16)%32-16
    a=(z-c-b*32)//1024
    assert z==a*1024+b*32+c and max(map(abs,(a,b,c)))<=9
    return (a,b,c)
def rotation(i,p,s):return sum(k*d*i[j]for j,d,k in zip(p,s,[1024,32,1]))
def group():
    return [(p,s)for p in permutations(range(3))for s in product((-1,1),repeat=3)if s[0]==1]
def graphs():
    for deg in product(range(7),repeat=4):
        if sum(deg)%2:continue
        a,b,c,d=deg
        for i in range(min(a,b)+1):
            for j in range(min(a-i,c)+1):
                l=a-i-j
                m=sum(deg)//2-a-d+l
                r,s=b-i-m,c-j-m
                if min(m,r,s)<0:continue
                assert l+r+s==d
                mult=prod(fac(v)for v in deg)//prod(fac(v)for v in(i,j,l,m,r,s))
                yield mult,((a,b,i),(c,d,s),(a,c,j),(b,d,r),(a,d,l),(b,c,m)),a+b-2*i
def inner(Q,g):
    perm={i:rotation(decode(i),*g)for v in Q.values()for i in v}
    return {(a,b,j):sum(x*Q[b,j].get(perm[p],0)for p,x in Q[a,j].items())for a,b in product(range(7),repeat=2)for j in range(min(a,b)+1)}
def certify(api,cam,s):
    _,Q,v,lo=refine.kernel(api,cam,s)
    old=json.loads((here.parent/'density_history_schmidt/checked.json').read_bytes())[cam]['plus'if s==1 else 'minus']
    assert {str(d):M.out(r)for d,r in v.items()}==old['ranks']
    assert M.out(lo)==old['half_squared_fourth_lower']
    identity=((0,1,2),(1,1,1))
    assert all(q.get(-p)==x for q in Q.values() for p,x in q.items())
    gs=group()
    assert len(set(gs))==24 and identity in gs
    table=list(graphs())
    a=inner(Q,identity)
    w=Counter();fees=[]
    for g in gs:
        b=inner(Q,g);g_sum=F()
        for mult,(x,y,u,v,m,n),z in table:
            tmp=mult*M.ur(min(a[x]*a[y],b[u]*b[v],b[m]*b[n]))
            w[z]+=tmp/24
            g_sum+=tmp
        if g==identity:assert M.out(g_sum)==old['half_squared_eighth']
        fees.append(M.out(g_sum))
    half_squared_eighth=sum(w.values())
    assert half_squared_eighth<F(old['half_squared_eighth'])
    moment=sum(t*r for t,r in w.items())
    row=dict(orbit=fees,origin=old['half_squared_eighth'],mean=M.out(half_squared_eighth),
             by_degree=[M.out(w[i])for i in range(13)],first_degree_moment=M.out(moment))
    print(cam,s,row['mean'],flush=True)
    return row
if __name__=='__main__':
    M.m.verify_projection()
    with refine.tool()as api:
        result={cam:{tag:certify(api,cam,s)for tag,s in [('plus',1),('minus',-1)]}for cam in 'AB'}
    file=here/'rotated.json'
    if '--write'in sys.argv:
        with file.open('x',encoding='ascii')as f:json.dump(result,f,indent=2);f.write('\n')
    else:assert json.loads(file.read_bytes())==result
