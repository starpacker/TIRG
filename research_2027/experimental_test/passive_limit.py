"""Apply the exponential odd-sector theorem at already reported sign witnesses."""
import math, json, sys
from pathlib import Path
from statistics import median
import frozen as f

def cap(x):
    a=1+math.sqrt(2)
    return min((15+2*x)/(15+6*x),(1+1/(1+4*a))*(1+a*a*x)*math.exp(-x))

def lower(b,gap):
    if b<=0:return 0.
    assert 0<b<1
    lo,hi=0.,2048.
    for _ in range(75):
        mid=(lo+hi)/2
        if cap(mid)>=b:lo=mid
        else:hi=mid
    assert cap(hi)<=b+1e-12
    return gap/(2*hi)

def invert(v,dt):
    if not v['general_ms']:return 0.
    return max(v['general_ms'],lower(v['general_kappa'],dt*(v['general_k']-1)),
               lower(v['kappa'],dt*(v['k']-1)),lower(v['free_kappa'],dt*(v['free_k']-1)))

def run(out):
    data=json.loads((out/'inertial.json').read_text())
    records={g:[invert(v,5.) for v in data[g]] for g in ('live','de')}
    for g,a in records.items():
        print(g,len(a),[sum(x>y for x in a) for y in (1,5,10)],median(a))
    for g in ('20','29'):
        records[g]={k:invert(data[g][k],.1) for k in ('full','best','fixed') if data[g][k]}
        print(g,records[g])
    m=json.loads((out/'nord.json').read_text())
    rows=[]
    for n,offset,k,score in m['records'][0]['hits']:
        logslack=score-m['cut']
        rows.append(dict(start=offset/10000,selection_bound=math.exp(logslack),
             flips=math.floor(logslack/(math.log(16)*max(3/k,4/(k+1))))))
    records['robustness']=rows
    print(rows[-1])
    f.save(records,out/'passive_limit.json')

if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'out'))
