"""Lower price of the separate absolute history inequalities, not of the physical correlation."""
from verify import *
from linear import meanlag
def barrier():
    a,b=basis_table(True)
    s,tr=collect(b)
    tariff=load('prepared')
    best={}
    notes={}
    for k,i in sorted(s):
        pair=k,i
        cases={}
        for d in s[pair]:
            scale=[]
            val=Counter()
            for tag,ar in b.items():
                if modes(tag[-1])!=pair:continue
                ell=tag[1]+1
                scale.append(F(tariff['old'][str(tag[-1])])/(h*ell))
                for t,c in meanlag(tag,ar[d]).items():val[t]+=c*h
            for tag,ar in tr.items():
                if modes(tag[-1])!=pair:continue
                ell=tag[1]+1
                cap=sum(F(v) for v in tariff['fresh'][str(tag[-1])].values())
                scale.append(cap/(1+h*ell*F(rate(tag[-1],d),1000)))
            lo,hi=enclose(val)
            gain=min(scale)*max(lo,-hi,F())
            cases[d]=gain
            notes[pair,d]=dict(delta=d,lag=interval((lo,hi)),slope=str(min(scale)))
        keep=max(cases,key=cases.get)
        best[pair]=keep,cases[keep]
    return dict(lower=fmt(sum(val for d,val in best.values()),False),
                tests={str(pair):dict(lower=fmt(v,False),**notes[pair,d]) for pair,(d,v) in best.items()})
if __name__=='__main__':print(json.dumps(barrier(),indent=1))
