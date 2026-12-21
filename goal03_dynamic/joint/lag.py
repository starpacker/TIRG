"""Hölder exponents and placement of terminal powers on the actual four observation times."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'collapse'))
from estimate import *
from math import log
from itertools import product
from scipy.optimize import linprog
import numpy as np
from fractions import Fraction as F
D=load('score_direct/verified')['Dminus2']
M=load('score_apply/static')['moments']
V=load('b_floor/checked')['flow']
n={9:6,18:12,45:24}
high=load('force_review/high2')
one=load('pair_force/one')
two=load('pair_force/direct')
def mono(series):return [F(v['upper']) for v in series]

@cache
def values(ty,key,r):
    tab={}
    def add(p,vec):
        for j in range(len(vec)):
            a=Q(j,vec,r)
            if (p,j) not in tab or tab[p,j]>a:tab[p,j]=a
    k=labels[key[0]]
    s=str(k)
    if ty=='force2':add(2,mono(two[key]))
    elif ty=='force1':add(3,mono(one[key]))
    elif ty=='field':
        for p in (2,6,8,10,12,14):add(p,number(M[s][str(p)]))
    elif ty=='rev':
        add(2,number(D[key]))
        for j in (3,4):
            vel=F(V['4']['nonzero'])/((1+k*F(V['4']['cn']))*2*n[k])
            add(j,[(up(F(high[s][str(j)][0]),F(1,j))+2*up(vel,F(1,4)))**j])
    else:
        assert ty=='fwd'
        for p in (3,4):add(p,number(high[s][str(p)]))
        add(2,[v*v for v in number(load('force_review/rms')[s]['D'])])
    return tab

@cache
def bound(groups):
    # The objective is used only to propose rational Hölder factors.
    cols=[(i,p,j,x) for i,g in enumerate(groups) for (p,j),x in values(*g).items()]
    m=len(groups)+2
    A=[[F(c==i) for c,p,j,x in cols] for i in range(m-2)]
    A+=[[F(1,p) for c,p,j,x in cols],[F(j,p) for c,p,j,x in cols]]
    b=[1]*(m-1)+[3]
    obj=[log(float(x))/p for c,p,j,x in cols]
    z=linprog(obj,A_eq=np.array(A,dtype=float),b_eq=b,bounds=(0,None),method='highs')
    assert z.success,groups
    t=[F(float(v)).limit_denominator(10**5) for v in z.x]
    assert min(t)>=0 and all(sum(a*w for a,w in zip(row,t))==y for row,y in zip(A,b))
    terms=[(x,v/p,[i,p,j,str(v)]) for v,(i,p,j,x) in zip(t,cols) if v]
    price=prod(up(x,y) for x,y,_ in terms)
    return price,[entry for _,_,entry in terms]
def run():
    move=load('collapse/account')['moved']
    rows=load('collapse/two')['rows']
    ref=load('score_apply/account')
    uu=load('orbit_new/prices')
    limits=load('collapse/transport')['base']
    main=F()
    endpoints=[]
    for x in ref['endpoints']:
        label=x['label']
        i=label[0]
        p=int(label[1])+1
        a=number(D[i]);b=number(M[str(labels[i])]['0'])
        g=F()
        for m in range(4):
            term=min(rt(a[j]*b[2*m-j]) for j in range(5) if 0<=2*m-j<=4)
            g+=term*comb(3,m)*F(p,250)**(3-m)*prod(h.A+4*r for r in range(m,3))
        f=min(rt(Q(j,a,p)*F(uu[i+str(12-2*j)]['upper'])) for j in (2,3))
        t=limits[label]
        c=min(F(x['cost']),g*F(t['early_variation'])+f*F(t['late_variation']))
        main+=c
        endpoints.append(dict(label=label,early=out(g),late=out(f),cost=out(c)))
    fee=F()
    table=[]
    for idx,(t,b,prev) in enumerate(zip(rows,move['rows'],ref['pairs'],strict=True)):
        i,j=t['pair']
        x=t['x']+1
        r=x-t['t']-int(t['kind']=='t_high')
        rem=[('field','acd'[k],r if d<0 else x-d) for k,d in t['rem']]
        rev=('rev',i,x)
        options=[(rev,('fwd',j,r),*rem)]
        together=[a for a,(_,z) in enumerate(t['rem']) if z==-1]
        if len(together)==2:options.append((rev,('force2',i+j,r)))
        for a in together:options.append((rev,('force1',j+rem[a][1],r),rem[1-a]))
        y,weights,groups=min((*bound(g),g) for g in options)
        price=y*F(b['variation'])
        fee+=min(price,F(prev['drift']))
        table.append(dict(groups=groups,weights=weights,cost=out(price),improved=price<F(prev['drift'])))
    total=F(ref['stationary'])+main+fee+F(ref['gradient'])
    return dict(stationary=ref['stationary'],common=out(main),drift=out(fee),gradient=ref['gradient'],
                sector_upper=out(total),improved=sum(t['improved'] for t in table),
                endpoints=endpoints,rows=table)
if __name__=='__main__':print(json.dumps(run(),indent=1))
