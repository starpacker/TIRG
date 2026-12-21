"""Read-only audit of the selected cross powers, endpoints and all 344 prices."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import json
import solve as solver

assert __debug__
here=Path(__file__).resolve().parent
assert Path(solver.__file__).resolve().parent==here

def load(key):
    return json.loads((here.parent/(key+'.json')).read_bytes())

def crosses():
    seen=Counter()
    z=solver.z
    for key,anchor in load('diagonal_force/params').items():
        k=z.m.K[key[0]]
        labels=z.m.keys(key[0])
        assert len(set(labels))==len(labels)==12
        power,terms=solver.problem(key)
        assert power==1
        it=iter(zip(terms,anchor['choices'],strict=True))
        for g,l,i,v,coef in z.m.Uterms(int(key[1])):
            for j,f in enumerate(labels):
                for h in labels[:j+1]:
                    (weight,[options]),[idx]=next(it)
                    assert weight==coef*(1+(f!=h))
                    A=f[0]+h[0]+i
                    B=f[1]+h[1]+v
                    direct=solver.choices(k,f,h,g,l,i,v)
                    if not direct:
                        seen['fallback']+=1
                        assert solver.choices(k,f,f,g,l,i,v) and solver.choices(k,h,h,g,l,i,v)
                    else:
                        assert direct==options
                    assert 0<=idx<len(options)
                    val,d=options[idx]
                    assert val>0 and sum(d.values())<=1
                    if not A+B:
                        assert not d
                        seen['zero_displacement_degree']+=1
                    elif direct:
                        orders={t[0] for t in d}
                        assert len(orders)==1
                        r=orders.pop()
                        q=F(A+B,r)
                        assert 0<q<=1 and sum(d.values())==q
                        n=bool(f[1])+bool(h[1])
                        H=F()
                        for (p,tag,u,b),exponent in d.items():
                            assert exponent>0 and p==r and tag in (-2,-1)
                            assert u==B/(2*q) and b==A/(2*q)
                            if tag==-2:H+=2*exponent
                        assert H in (0,min(F(n),2*q)) and H<=B
                        if q==1:
                            assert g==l==f[2]==h[2]==0
                            for label in (f,h):
                                theta=H/n if label[1] else F()
                                sig=solver.x.graph.sig(k,'D',label,theta)
                                assert set(sig)=={(0,0)} and sig[0,0]>0
                            seen['infinite_gaussian_exponent']+=1
                    seen['total']+=1
        assert next(it,None) is None
    assert seen==Counter(total=36270,zero_displacement_degree=45,
                         infinite_gaussian_exponent=270,fallback=0)
    return dict(seen,fallback=seen['fallback'])

def prices():
    bundle=load('diagonal_force/prices')
    singles=load('tilted/single')
    checked=load('diagonal_force/checked')
    assert set(checked)=={f'{a}{p}' for a in 'acd' for p in range(5)}
    for key,row in checked.items():
        K={'a':'9','d':'18','c':'45'}[key[0]]
        j=int(key[1])
        price=F(bundle['force_rms'][K][j])
        previous=F(singles[K][j])
        square=F(row['upper'])
        assert 0<price<=previous and price**2>=min(square,previous**2)
        assert (price-F(1,10**22))**2<square
    prior=load('tilted/prices')['pairs']
    fresh=load('diagonal_force/pairs')['pairs']
    dual=load('tilted_dual/upper')
    meta=load('collapse/two')['rows']
    full=load('diagonal_force/combined')['full']
    moved=0
    assert len(prior)==len(full['variation'])==344
    for i,(row,old,new,v,t) in enumerate(zip(bundle['pairs'],prior,fresh,dual,meta,strict=True)):
        mutable=t['x']<3 and all(x<0 for _,x in t['rem'])
        if mutable:
            assert t['kind']!='middle' and t['pair'][0] in 'ad'
            moved+=1
        assert 0<F(v)<=F(old['drift'])
        for label in ('drift','gradient'):
            target=min(F(old[label]),F(new[label]))
            if label=='drift':target=min(target,F(v))
            assert 0<=F(row[label])-target<F(1,10**18)
    assert moved==45
    for label in ('drift','gradient'):
        values=list(map(lambda t:F(t[label]),bundle['pairs']))
        assert min(values)>=0
        from_printed=sum(x*F(full['variation'][str(i)]) for i,x in enumerate(values))
        # move.run multiplies before rounding each printed variation up to 20 places.
        difference=from_printed-F(full['by_term'][label])
        assert -F(1,10**20)<=difference<=sum(values)/10**20
    return dict(rms=len(checked),rows=len(prior),mutable=moved)

if __name__=='__main__':
    print(json.dumps(prices()),flush=True)
    print(json.dumps(crosses()),flush=True)
