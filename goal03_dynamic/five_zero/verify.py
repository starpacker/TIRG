"""Small independent identities. Add --full to regenerate three pricing receipts in memory."""
from measure import *
from goal03_dynamic.six_review import cuts
from goal03_dynamic.six import kernel as six

def full():
    from reverse import run_reverse
    from physical import run_physical
    for name,fn in [('measure',run),('reverse',run_reverse),('physical',run_physical)]:
        assert json.loads(json.dumps(fn()))==json.loads((here/(name+'.json')).read_bytes())
        print(name,'OK',flush=True)

def check():
    assert weights()==cuts.words()
    # Enumerate all nonzero leaves directly, without a prescribed split.
    shells=modes-{zero}
    counts=[]
    for k in legs:
        pair={(p,r) for p,r in product(shells,repeat=2) if total((p,r))==k}
        assert pair=={(x,y) for p,r,d in pairs(k) for x,y in ((p,r),(r,p))}
        counts.append(len(pair))
    # Audit every admissible length list and detuning against ordered integration.
    n=0
    pre=Counter()
    for t,w in weights().items():
        for j in range(-1,max(t)):
            for i,k in enumerate(legs):
                if t[i]<=j:continue
                for delta in {z for x,y,z in pairs(k)}:
                    assert cut(t,j,i,delta,w)
                    n+=1
        for (r,b,z),c in six.cut(t,-1,w).items():
            assert z==0
            pre[r,b]+=c
    p=preparation(pre)
    q0=tuple(map(F,json.loads((here.parent/'six/kernel.json').read_bytes())['stationary_coefficient']))
    m=json.loads((here/'measure.json').read_bytes())
    r=json.loads((here/'reverse.json').read_bytes())
    assert counts==m['ordered_pair_counts']
    diff={}
    for key in ('preparation','endpoint','combined'):
        data=[absolute(tuple(map(F,z[key]))) for z in m['static_details']]
        diff[key]=interval(addall(data)[2:])
    check=F(diff['preparation'][0])+F(diff['endpoint'][0])
    assert check>F('29.8')*F(diff['combined'][1])
    for z in range(3):
        same=[v for v in m['static_details'] if v['opposites']==z]
        for v in same:
            L=[tuple(k) for k in v['legs']]
            assert len(L)==5 and total(L)==zero
            assert sum(k==neg(l) for k,l in combinations(L,2))==z
        H=r['by_opposites'][str(z)]
        A=m['by_opposites'][str(z)]
        assert H['signed']==A['drift_before_regrouping']['signed']
        ep=addall([tuple(map(F,v['endpoint'])) for v in same])
        x=addall([ep]+[tuple(F(k,1000)*F(t) for t in H['by_slot'][s]['signed'])
                         for k,s in zip(Q,'acd')])
        u,v=map(F,A['kernel']['signed'])
        assert max(x[0],u)<=min(x[1],v)
    return dict(word_cell_slot_detunings=n,static_variation=diff,
                six_comparison_only=dict(preparation=interval(p),combined=interval(addall([p,q0]))))
if __name__=='__main__':
    print(json.dumps(check(),indent=1))
    if '--full' in sys.argv:full()
