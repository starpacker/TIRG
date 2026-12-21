"""Exact validation of rational transfer fractions and contact controls."""
from transport import *
assert __debug__
def load(stem):return json.loads((home/(stem+'.json')).read_text(encoding='utf-8-sig'))
def midpoint(t):return (t[0]+t[1])/2
def sbasis(a):
    return {q(next(x for x,y in label if y==-3)):channels for label,channels in a.items()}
def split(a,s,tariff,L):
    charges=Counter()
    eq=defaultdict(list)
    cn={}
    rate={}
    for (k,i),row in s.items():
        p=tariff['projection'][str((k,i))]
        cf,cr=F(),F()
        for d,y in row.items():
            z=L[k,i,d]
            cf=max(cf,abs(z))
            cr=max(cr,absmax(tuple(x-z for x in enclose(y))))
            eq[k,d].append(F(i,500)*z)
            if d==p.get('delta'):
                tag=tuple(sorted((k,i)))
                cn[tag]=cn.get(tag,F())+z
                rate[tag]=max(rate.get(tag,F()),F(p['contact']))
        charges['forward']+=cf*F(p['forward'])
        charges['reverse']+=cr*F(p['reverse'])
    charges['contact']=sum(abs(v)*rate[k] for k,v in cn.items())
    for k,row in sbasis(a).items():
        p=next(tariff['projection'][str(key)] for key in sorted(s) if key[0]==k)
        z=max(absmax(tuple(y+sum(eq[k,d]) for y in cc)) for d,cc in row.items())
        charges['common']+=z*F(p['common'])
    return charges

def prm(a,b,tariff,weights,control):
    trade={}
    kept=Counter()
    remainder={}
    for i,key in enumerate(sorted(b)):
        w={d:weights[(key,d)] if (key,d) in weights else weights[key] for d in b[key]}
        trade[key]={d:{t:c*w[d] for t,c in row.items()} for d,row in b[key].items()}
        remainder[key]={d:{t:c*(1-w[d]) for t,c in row.items()} for d,row in b[key].items()}
    _,old=measure(remainder)
    for key in old:
        kept[modes(key[-1])]+=old[key]*F(tariff['old'][str(key[-1])])
    s,fresh=collect(trade)
    assert conservation(trade,s,fresh)==56
    _,each=measure(fresh)
    costs=Counter()
    for tag,u in each.items():
        for term,x in tariff['fresh'][str(tag[-1])].items():costs[term]+=F(x)*u
    projection=split(a,s,tariff,control)
    total=sum(kept.values())+sum(costs.values())+sum(projection.values())
    def view(row):return {str(k):fmt1(v) for k,v in row.items()}
    return dict(upper=fmt1(total),retained=fmt1(sum(kept.values())),retained_by_pair=view(kept),
        residual=fmt1(sum(costs.values())),by_term=view(costs),projection=fmt1(sum(projection.values())),
        at_zero=view(projection),fractional=sum(0<w<1 for w in weights.values()),
        outside=sum(w<0 or w>1 for w in weights.values()),
        fully_transferred=sum(w==1 for w in weights.values()),fully_retained=sum(w==0 for w in weights.values()))

def verify(detailed=False):
    a,b=basis_table(True)
    tariff=load('prepared')
    trial=load('refined' if detailed else 'trial')
    tags=[(t,d) for t in sorted(b) for d in sorted(b[t])] if detailed else sorted(b)
    weights={t:F(trial['weights'][str(t)]) for t in tags}
    s,channels=collect(b)
    control={(k,i,d):F(trial['control'][str((k,i,d))]) for (k,i),row in s.items() for d in row}
    return prm(a,b,tariff,weights,control)
if __name__=='__main__':print(json.dumps(verify('--detuning' in sys.argv),indent=1))
