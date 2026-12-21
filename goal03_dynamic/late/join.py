"""Late single-field adjoint equations on the signed transport faces."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from functools import cache
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'shifted'))
import combine as parent
m=parent.m
plain=m.relation
N=m.N
h=m.h
load=parent.load
def row(i,p,j,tag):
    k=p*N+j
    if k==4*N and tag=='p':return {}
    name=tag+'L'+i+str(k) if tag=='p' else tag+'L'+i+str(p)+'_'+str(j)
    return {name:F(1,100) if tag=='p' else F(1)}
def relation(pr):
    for w,c,a,name in plain(pr):
        if name=='late':continue
        if name=='stat':
            a=a.copy()
            for i in 'ad':a.update(row(i,0,0,'p'))
        yield w,c,a,name
    for i in 'ad':
        for p in range(4):
            tag=i+str(p)
            r=pr['labels'][tag]
            factor=F(m.t.kk.exp0(m.t.q(i)*(p+1))+2,m.t.kk.S*(N+1))
            names=['b'+tag+'_'+str(l) for l in range(m.B+1)] if p<3 else []
            for j in range(N+1):
                v=Counter()
                P=row(i,p,j,'p')
                c=row(i,p,j,'c')
                m.merge(v,(h*m.Q,P),(2*m.q[i],c))
                if j:m.merge(v,(j,P),(-j,row(i,p,j-1,'p')))
                if j<N:m.merge(v,(N-j,row(i,p,j+1,'p')),(j-N,P))
                C=Counter({k:w for k,w in zip(names,m.t.elev()[j]) if w})
                m.merge(C,(-1,c))
                R=m.merge(Counter(),(-1,c),(-h,P))
                yield factor*F(r['late']),F(),C,'late'
                yield factor*F(r['late_R']),F(),R,'late_R'
                yield factor*F(r['late_M']),F(),v,'late_M'
def install():
    parent.install()
    m.relation=relation
def run():
    install()
    pr=load('late/prices')
    if '--same' in sys.argv:
        def same(pr):
            for w,c,a,name in relation(pr):
                yield w,c,{k:v for k,v in a.items() if not k.startswith(('pL','cL'))},name
        m.relation=same
        return m.propose(pr)
    if '--plain' in sys.argv:
        m.relation=plain
        return m.propose(pr)
    if '--propose' in sys.argv:return m.propose(pr)
    vals=load('late/params')
    # Eliminate new columns only and recompute signed integrals in the same basis.
    res=m.run(pr,vals)
    prev=m.run(pr,{k:v for k,v in load('shifted/params').items() if k[1]!='L'})
    res['older_controls']=prev['full']['sector_upper']
    res['without_new_adjoint_same_older_variables']=m.run(pr,{k:v for k,v in vals.items() if k[1]!='L'})['full']['sector_upper']
    fixed=load('late/same')
    assert not any(k.startswith(('pL','cL')) for k in fixed)
    res['reoptimized_same_basis']=m.run(pr,fixed)['full']['sector_upper']
    m.relation=plain
    # Same signed prices and b faces, use original degree-eight late charge.
    res['reoptimized_old_form']=m.run(pr,load('late/plain'))['full']['sector_upper']
    res['prior']=load('shifted/combine')['full']['sector_upper']
    return res
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
