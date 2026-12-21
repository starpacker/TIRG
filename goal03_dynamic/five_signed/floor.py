"""Dual test for the cost of any rational or real transfer and contact controls."""
from verify import *
from math import ceil
def data():
    _,b=basis_table(True)
    tariff=load('prepared')
    signs=sorted(b)
    keys=sorted(collect(b)[1])
    rows=defaultdict(dict)
    for tag,vals in b.items():
        T=collect({tag:vals})[1]
        pair=modes(tag[-1])
        for d,row in vals.items():
            lo,hi=enclose(integral(row))
            cap=max(lo,-hi,F())*F(tariff['old'][str(tag[-1])])
            rows[pair,d][tag]=(cap,{k:enclose(integral(v[d])) for k,v in T.items()})
    labels={k:sum(map(F,tariff['fresh'][str(k[-1])].values())) for k in keys}
    return keys,labels,rows
def propose(keys,labels,rows):
    from scipy.optimize import linprog
    candidate={}
    for pair,d in rows:
        unknown=[k for k in keys if modes(k[-1])==pair]
        def num(x):return float(10**9*x)
        ar=rows[pair,d]
        A=[[num(midpoint(c.get(k,(0,0)))) for k in unknown] for cap,c in ar.values()]
        b=[num(cap) for cap,c in ar.values()]
        v=[-sum(col) for col in zip(*A)]
        limits=[(-float(labels[k]),float(labels[k])) for k in unknown]
        sol=linprog(v,A+[[-x for x in row] for row in A],b*2,bounds=limits)
        if not sol.success:continue
        old=candidate.get(str(pair),dict(rate=0))
        if -sol.fun>old['rate']:
            candidate[str(pair)]=dict(rate=-sol.fun,d=d,
                    y={str(k):str(F(round(x*10**8),10**8)) for k,x in zip(unknown,sol.x)})
    return {p:dict(d=rec['d'],y=rec['y']) for p,rec in candidate.items()}
def verify_dual(keys,labels,rows,dy):
    costs=F()
    tests={}
    for pair,d in rows:
        rec=dy[str(pair)]
        if d!=rec['d']:continue
        y={k:F(rec['y'][str(k)]) for k in keys if modes(k[-1])==pair}
        scale=F(1)
        for k,w in y.items():
            if w:scale=min(scale,labels[k]/abs(w))
        gain=F()
        for tag,(cap,ar) in rows[pair,d].items():
            v=addall([tuple(sorted([w*y[k] for w in c])) for k,c in ar.items()])
            charge=absmax(v)
            if charge:scale=min(scale,cap/charge)
            gain+=v[0]
        assert 0<=scale<=1
        val=scale*gain
        tests[str(pair)]=dict(delta=d,scale_lower=fmt(scale,False),lower=fmt(val,False))
        costs+=val
    assert len(tests)==7
    return dict(lower=fmt(costs,False),tests=tests)
if __name__=='__main__':
    args=data()
    val=propose(*args) if '--propose' in sys.argv else verify_dual(*args,load('dual'))
    print(json.dumps(val,indent=1))
