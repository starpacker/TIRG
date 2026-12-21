"""Combine equilibrium derivative contacts before taking absolute values."""
from joint import *
def contact():
    s=tighten()
    base=json.loads((home/'cost.json').read_text(encoding='utf-8-sig'))
    tab=json.loads((home/'transport.json').read_text(encoding='utf-8-sig'))['by_split']
    keys=list(map(int,base['projected']))
    def pr(i,j):
        group,pairs,rest=by_mark(i,j)
        if not pairs:return F(),F(),F()
        (r,d),=pairs
        lo,hi=map(F,tab[str(i)]['channels'][str(d)]['S'][str(j)])
        shifts=tuple(sorted(min(b,neg(b)) for b in (r,*rest)))
        return 2*lo,2*hi,priceblock('plain',zero,shifts,5,8,True)
    rates={(i,j):pr(i,int(j)) for i in keys for j in tab[str(i)]['S']}
    trials=[]
    for ind in product(*(base['projected'][str(i)]['cases'].items() for i in keys)):
        bare=F()
        contacts=defaultdict(list)
        bc={}
        choices={}
        for i,(key,u) in zip(keys,ind):
            bare+=sum(F(u.get(w,0)) for w in ('common','forward','reverse'))
            choices[i]=json.loads(key)
            for j in choices[i]:
                lo,hi,B=rates[i,str(j)]
                tag=str(sorted((i,j)))
                assert tag not in bc or bc[tag]==B
                bc[tag]=B
                contacts[tag].append((lo,hi))
        fee={k:rounded(absmax(addall(y))*bc[k]) for k,y in contacts.items()}
        val=bare+sum(fee.values())
        trials.append((val,dict(choices=choices,base=fmt1(bare),contacts={k:fmt1(v) for k,v in fee.items()})))
    best,price=min(trials,key=lambda x:x[0])
    return dict(count=len(trials),upper=fmt1(best),**price)
if __name__=='__main__':print(json.dumps(contact(),indent=1))
