"""Cross-layer closure, source counts and simultaneous controls, without an L fit."""
from audit import lift
from roots import *

def common():
    raw=[set() for _ in range(9)]
    for n in (7,8):
        for B,t,a,b in load_terms(n):
            raw[len(B)].add(B)
    out={}
    for size in (4,5):
        allB=raw[size]
        source={lift(B) for B in allB}
        recovered=Counter()
        for A in source:
            for j in range(len(A)):
                B=qk.canon(A[:j]+A[j+1:])
                assert lift(B)==A
                recovered[B]+=1
        assert set(recovered)==allB
        out[size+1]=dict(stems=len(recovered),columns=len(source),
                        derivative_multiplicity=dict(sorted(Counter(recovered.values()).items())))
    return out

def counts():
    prior=qk.read('static_bridge/cert')
    old=qk.assemble_input()[1]
    a={n:Counter() for n in range(1,9)}
    ambient=qk.read('density_fifth/six_budget')['burnside']
    def check(n,yes,l,r):
        l,r=F(l),F(r)
        assert l<=r and (l*r>0 or l==r==0)
        if l*r>0:
            a[n]['all']+=1
            a[n]['previous']+=int(yes)
    for k,(l,r) in prior.items():
        if k=='Y':check(1,False,l,r)
        if k.startswith('pair'):check(2,False,l,r)
    assert all(F(x)==0 for x in qk.read('density_six/audit')['pure_zero_cubic'])
    for n,file in ((3,'density_static/cubic'),(4,'density_four/four'),(5,'density_fifth/five')):
        for tag,H,l,r in qk.read(file)['rows']:check(n,bool(tag),l,r)
    with gzip.open(here.parent/'density_six'/'words6.json.gz','rt',encoding='ascii') as fp:
        for yes,H,l,r in json.load(fp):check(6,yes,l,r)
    for row in qk.read('density_top/prices'):
        n=row['degree']
        a[n]['all']=row['merged']
        a[n]['previous']=row['previous']
        assert row['remaining']['uncertain']==0
        assert row['remaining']['nonzero']+row['previous']==row['merged']
        assert all(F(l)*F(r)>0 and 10**36*min(abs(F(l)),abs(F(r)))>row['max_width_units']
                   for H,(l,r) in old.items() if len(H)==n)
    for n,row in a.items():
        row['zero']=ambient[str(n)]['with_zeros']-row['all']
    assert sum(z['previous'] for z in a.values())==81 # T0, plus all 80 recosted coordinates
    return dict(degrees=a,nonconstant=sum(z['all'] for z in a.values()),
               nonconstant_zero=sum(z['zero'] for z in a.values()),controls=common())
if __name__=='__main__':print(json.dumps(counts(),indent=1))
