"""Price all contiguous histories with at least five centered uniform powers."""
from pathlib import Path
import sys
place=Path(__file__).resolve().parent
sys.path.insert(0,str(place.parent/'density_eight'))
import both
import wickbank as wk
from both import pr,combine,old,F,json,coeff
from collections import defaultdict
from math import ceil
assert wk.c.here==place.parent/'cubic_control'
read=pr.read
source=read('density_nine/channels')
cn={int(j):F(y)for j,y in source['wick'].items()}
assert all(cn[k]==x for k,x in coeff.items())
plain=wk.input_word
def extended(early,key):
    if key[0]:
        yield from plain(early,key)
        return
    i,s=early
    rest=list(wk.legs)
    for v in (i,*s):rest.remove(wk.RATES[v])
    assert rest and not key[1] and not key[3]
    yield wk.c.enc(rest)
def setup():
    x=wk.organize()
    return {t:k+[(0,0,j,0)for j in range(7)]for t,k in x.items()}
def kernel():
    wk.input_word=extended
    bank=[]
    for ix,(e,labels) in enumerate(setup().items()):
        row=wk.covariance(e,labels)
        if '--log' in sys.argv:print(ix,row['outputs'],file=sys.stderr,flush=True)
        bank.append(row)
    return bank
def dual():
    # Match the old first block exactly. Replaying at one more zero level
    # does not change a single covariance between the split labels.
    x=read('density_five/matrices')
    y=read('density_peak/matrices')
    assert len(x)==len(y)==14
    count=0
    for s,t in zip(x,y):
        n=len(s['cols'])
        assert s['grid']==t['grid'] and s['cols']==t['cols'][:n] and s['early']==t['early']
        assert s['lower']==[row for row in t['lower']if row[1]<n]
        count+=len(s['lower'])
    return count
def static():
    data=old.base()
    contact=read('density_eight/channels')
    for label,y in contact['endpoint'].items():
        k,b=old.indices(label)
        left=list(wk.legs)
        left.remove(wk.RATES[k]);left.remove(wk.RATES[b])
        d=both.det(wk.RATES[k],wk.RATES[b])
        for j,x in coeff.items():
            z=old.c.enc(left+[both.plus(wk.RATES[k],wk.RATES[b])]+[(0,0,0)]*j)
            C,P,A=data[z]
            C=old.add(C,old.mul(old.bounds(y),x))
            for a in set(left):
                key=','.join(map(str,(k,wk.q(a),d,j,b)))
                y0=old.mul(old.bounds(contact['static'][key]),x)
                C=old.add(C,old.mul(y0,F(wk.q(a),500)))
                i=old.c.id0[a]
                A[i]=old.add(A.get(i,(F(),F())),y0)
            data[z]=[C,P,A]
    for j,x in cn.items():
        C=old.mul(old.bounds(source['endpoint']['9' if j%2 else '6']),x)
        mark={}
        for t,k in wk.RATES.items():
            z=old.mul(old.bounds(source['propagated'][f'{t},{j}']),x)
            C=old.add(C,old.mul(z,F(t,500)))
            mark[old.c.id0[k]]=z
        word=old.c.enc(list(wk.legs)+[(0,0,0)]*j)
        assert word not in data
        data[word]=[C,(F(),F()),mark]
    n,x=old.measure(old.expand(data))
    return dict(equal_time=len(data),orbits=n,prices={'inside':x['inside']})
def dynamic():
    rn=read('density_nine/packet')
    assert rn['grid']==pr.grid and rn['degree']==32
    table=both.tables()
    for a,b in zip(table,rn['pieces'],strict=True):
        assert a[0]==b[0]
        assert len(b[1])==7 and all(k[0]==0 for k,_,_ in b[1])
        a[1].extend(b[1])
    def item(name):
        if name=='density_five/packet':return dict(pieces=table,degree=32,grid=pr.grid)
        if name=='density_five/matrices':return read('density_peak/matrices')
        return read(name)
    pr.factor=cn
    pr.read=item
    try:dyn=pr.run()
    finally:pr.read=read
    return dyn
def run():
    count=dual()
    dyn=dynamic()
    stat=read('density_peak/static')
    sol=combine.solve(dyn,stat,144)
    return dict(unchanged_entries=count,result=sol,proposal=dyn)
if __name__=='__main__':
    if '--kernel' in sys.argv:print(json.dumps(kernel(),separators=(',',':')))
    elif '--static' in sys.argv:print(json.dumps(static(),indent=1))
    else:print(json.dumps(run(),indent=1))
