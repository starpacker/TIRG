"""Remove a common force at equal lag, including the post-subdivision signed prices."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from collections import defaultdict,Counter
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'linked_lag'))
import subcell as sub
from weight import configure,load,m
assert __debug__
order='acd'
def coord(a):
    key,=[k for k in a if k.startswith('c')]
    return key[1],int(key[2]),int(key.split('_')[1])
def cost(data):
    v=load('common_mass/early')
    tab={}
    for p in range(4):
        for i in order:
            old=data['labels'][i+str(p)]
            assert F(old['center'])==F(v[i]['center'])
            tab[i,p]=F(old['radius']),F(v[i]['rows'][p]['radius'])
    return tab
def linked(base,tab):
    def iterate(pr):
        check=Counter()
        count=0
        for w,c,a,k in base(pr):
            if k!='ibp':
                yield w,c,a,k
                continue
            i,p,n=coord(a)
            def ref(b):return 'bMass'+b+str(p)+'_'+str(n)
            val={ref(i):1} if i!='d' else {ref('a'):-1,ref('c'):-1}
            check.update(val)
            assert w*(m.N+1)==tab[i,p][0]
            yield w,c,{**a,**{j:-v for j,v in val.items()}},k
            yield tab[i,p][1]/(m.N+1),c,val,'reduced'
            count+=1
        assert not any(check.values()) and count==12*(m.N+1)
    return iterate
def minimum(tab,p,vec):
    # Dual optimum in one variable, with an independent primal transfer replay.
    high=min(sum(tab[i,p]) for i in order)
    Z={high,-high}
    for i in order:
        r,s=tab[i,p]
        if abs(r-s)<high:Z.update((r-s,s-r))
    def value(z):
        return sum(abs(u)*min(r,s+(z if u>0 else -z)) for u,(r,s) in
                   zip(vec,(tab[i,p] for i in order),strict=True))
    ans=max(value(z) for z in Z)
    assert 0<=ans<=sum(abs(u)*tab[i,p][0] for i,u in zip(order,vec))
    return ans
def discount(pr,params,tab,M):
    coeff=defaultdict(list)
    c=defaultdict(F,{k:F(v,m.scale) for k,v in params.items()})
    c['']=F(1)
    for w,mid,a,k in m.relation(pr):
        if k!='ibp':continue
        i,p,n=coord(a)
        assert n==len(coeff[i,p])
        coeff[i,p].append(m.dot(c,a))
    prior=total=F()
    for p in range(4):
        vecs=[sub.dyadic(coeff[i,p],M) for i in order]
        for cell in zip(*vecs,strict=True):
            for row in zip(*cell,strict=True):
                prior+=sum(abs(u)*tab[i,p][0] for i,u in zip(order,row))
                total+=minimum(tab,p,row)
    return prior/(M*(m.N+1)),total/(M*(m.N+1))
def run():
    d=load('free_mean/prices')
    b,pr=configure(d,True)
    tab=cost(d)
    original=m.relation
    b.relation=linked(original,tab)
    if '--propose' in sys.argv:return b.propose(pr)
    par=load('free_mean/controls')
    raw=b.run(pr,par)
    b.relation=original
    jac=load('free_mean/jac')['checked']['upper']
    def trial(params):
        basic=b.run(pr,params)
        grid=8
        split=sub.finish(d,params,basic,grid,True,load('free_mean/direct'),jac,load('free_mean/terminal'))
        before,after=discount(pr,params,tab,grid)
        assert before<=F(split['endpoint']['ibp'])<before+F(1,10**20)
        best=m.out(F(split['sector_upper'])-before+after)
        return dict(cells=split,earlier=m.out(before),reduced=m.out(after),sector_upper=best)
    new=trial(par)
    previous=trial(load('linked_lag/weighted_params'))
    return dict(gate_D=False,reopen=False,full=raw['full'],old=previous,new=new,
                sector_upper=min((new['sector_upper'],previous['sector_upper']),key=F))
if __name__=='__main__':print(json.dumps(run(),indent=1))
