"""Rational recombination. No physical sampling and no relabelling of the old estimates as intervals."""
from pathlib import Path
from fractions import Fraction as F
from math import prod, factorial, comb, isqrt, ceil
import json,sys
from collections import Counter
from itertools import permutations,product
import struct
import numpy as np
root=Path(__file__).resolve().parent
def load(s):
    return json.loads((root.parent/(s+'.json')).read_bytes(),parse_float=lambda x:F(float(x)))
def up(x):
    z=ceil(x*10**19)
    return ('-'if z<0 else '')+str(abs(z)//10**19)+'.'+str(abs(z)%10**19).zfill(19)
def rt(x):
    a=isqrt(x*10**48//1)
    assert isinstance(x,F)
    return F(a+(a*a<10**48*x),10**24)
def read(s):
    return load('density_insert/'+s)
force=list(map(F,load('density_pre_exact/transfer')['force_squared']))
ref={i:read(i+'9')for i in 'acd'}
def coeff(m,n,j):
    return comb(m,j)*comb(n,j)*factorial(j)*rt(F(factorial(m+n-2*j),factorial(m)*factorial(n)))
def transport(channel):
    out=[F()]*10
    for r,y in enumerate(channel):
        for n,z in enumerate(force):
            for j in range(min(n,r)+1):out[r+n-2*j]+=y*rt(z)*coeff(r,n,j)
    return out
def anchor():
    # Direct arbitrary fixed trial for ranks 1..4 vs. actual uncorrected 9-point coefficients.
    direct=root.parent/'density_insert_contact'
    target=dict(a=(1,0,0),d=(-1,-1,0),c=(1,2,0))
    modes=[k for k in product(range(-3,4),repeat=3)if sum(u*u for u in k)<=9]
    index={k:i for i,k in enumerate(modes)}
    q=[1487+4500*sum(u*u for u in k)for k in modes]
    out={}
    with np.load(direct/'before.npz')as before:
        for s,t in target.items():
            old=np.fromfile(direct/(s+'old'),dtype='<u8,<f8,<f8')
            z=before[s]
            assert np.array_equal(old['f0'],z['f0'])
            G=[]
            for P in permutations(range(3)):
                for sig in product((-1,1),repeat=3):
                    def act(v):return tuple(a*v[j]for j,a in zip(P,sig))
                    if act(t)==t:G.append([index[act(k)]for k in modes])
            arr=[F()]*10
            for tag,a,b in zip(old['f0'],old['f1'],z['f1']):
                n=int(tag)>>56;assert 1<=n<=4
                w=tuple((int(tag)>>(7*j))%128 for j in range(n))
                assert all(sum(row)==0 for row in zip(t,*(modes[v]for v in w)))
                orbit={tuple(sorted(g[i]for i in w))for g in G}
                var=F(prod(factorial(r)for r in Counter(w).values())*500**n,len(orbit)*prod(q[i]for i in w))
                arr[n]+=var*(F(float(a))-F(float(b)))**2
            out[s]=[rt(z)for z in arr]
    return out
def layers():
    # Scalar table upper budgets. Add absolute envelopes only before combining with force.
    pieces={};depth=0
    for E in ('a','d','da','dd','dc','ac','dac','ddc'):
        x=load('density_ou_guard/'+E+'_scalar')
        assert x['meta']['max_depth']<=300 and x['meta']['depth']<=26
        assert x['meta']['records']<2_000_000
        depth=max(depth,x['meta']['max_depth'])
        for key,row in x['terms'].items():
            i,S,R,mask=key.split(':')
            if i not in pieces:
                pieces[i]={k:[F()]*10 for k in ['coefficients','alias_tail','contact','sampling_roundoff','transform_roundoff']}
            v=pieces[i]
            if S:
                for j,(n,u)in enumerate(((0,0),(1,0),(1,1),(2,0),(2,1),(2,2))):
                    for r,(z,tail)in enumerate(row[j]):
                        if not r:continue
                        m=r-n+2*u
                        if m<u:
                            assert not z and not tail;continue
                        eps=2*F('2.352')**18/factorial(18)
                        v['contact'][r]+=coeff(m,n,u)*(rt(F(z))+(eps+F('1e-9'))*rt(F(tail)))
                continue
            for r,w in enumerate(row):
                z=[rt(F(k))for k in w]
                v['coefficients'][r]+=sum(z[:23])
                v['alias_tail'][r]+=2*F('3.024')**23/factorial(23)*z[23]
                v['transform_roundoff'][r]+=F('1e-9')*z[23]
                v['sampling_roundoff'][r]+=F('1e-9')*z[24]
    for i,terms in pieces.items():
        for k,x in terms.items():
            if k!='contact':assert not any(x[7:]);x=transport(x[:7])
            terms[k]=[v*F('1.00001')if j else F()for j,v in enumerate(x)]
    return pieces
def price():
    pieces=layers()
    direct=anchor()
    ori=read('energy')
    import_adjust=load('density_insert_contact/block')['summary']
    old_error=read('remainder')['fields']
    bills={}
    for i,table in pieces.items():
        main=list(map(F,ori[i]))
        if i!='c':
            main[6:9]=load('density_mark_project/emit_'+i)['upper']
            main[9]=load('density_mark_project/ninth_'+i)['upper']
        for j in range(5):main[j]=F()
        main[5]=F()
        table['direct_anchor']=direct[i]
        table['main']=main
        post=[sqrt*F('1.4') for sqrt in [sum(rt(F(Y['squared'][j][0]))for Y in ref[i]) for j in range(1,8)]]
        rel=F('4e-6')
        table['terminal_roundoff']=[rel*(x+z)+F('1e-60')if j else F() for j,(x,z)in enumerate(zip(transport(post),main))]
        total=[sum(terms[j]for terms in table.values())for j in range(10)]
        previous=[F()]*10
        for j in range(5,10):
            a=import_adjust[i]['by_degree']
            previous[j]=F(old_error[i]['orders'][j])+main[j]+(a[j][3]+a[j][6]if j<len(a)else F())
        bills[i]=dict(parts={k:list(map(up,v))for k,v in table.items()},
           guarded=list(map(up,total)),previous=list(map(up,previous)),increase=[up(a-b)for a,b in zip(total,previous)])
    return bills
if __name__=='__main__':
    b=price()
    for i,v in b.items():
        print(i,'L2 upper',sum(float(t)**2 for t in v['guarded'])**.5)
        for k,r in v['parts'].items():
            print(k,' '.join('%.3g'%float(z)for z in r[1:]))
    path=root/'bounds.json'
    if '--write'in sys.argv:
        with path.open('x')as f:json.dump(b,f,indent=1);f.write('\n')
    if path.exists():assert b==json.loads(path.read_bytes())
