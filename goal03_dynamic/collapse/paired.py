"""Use actual same-time factors with fixed two-kernel transfer."""
from estimate import *
import json
def calculate():
    one=load('pair_force/one')
    two=load('pair_force/direct')
    D=inputs()
    moments=load('collapse/moments')
    s=load('collapse/account')
    V=load('collapse/two')
    for tag in ('early','moved'):
        base=s[tag]
        details=[]
        value=F()
        group=[F(),F(),F()]
        for row,t in zip(base['rows'],V['rows'],strict=True):
            a,b=t['pair']
            p=t['x']+1
            h=p-t['t']-int(t['kind']=='t_high')
            cost=F(row['drift'])
            q=rt(Q(4,D[a],p))*F(row['variation'])
            indices=[r for r,(k,z) in enumerate(t['rem']) if z==-1]
            if len(indices)==2:
                v=[F(u['upper']) for u in two[a+b]]
                cost=min(cost,q*rt(Q(2,v,h)))
            for idx in indices:
                k=t['rem'][idx][0]
                j,z=t['rem'][1-idx]
                lag=p if z==0 else h if z==-1 else p-z
                v=[F(u['upper']) for u in one[b+'acd'[k]]]
                l=number(moments[keys[j]]['6'])
                cost=min(cost,q*up(Q(1,v,h),F(1,3))*up(Q(4,l,lag),F(1,6)))
            group[len(indices)]+=cost
            details.append(out(cost))
            value+=cost
        total=sum(F(base[key]) for key in ('stationary','common','derivative'))+value
        s[tag]=dict(drift=out(value),groups=list(map(out,group)),sector_upper=out(total),drift_rows=details)
    return s
if __name__=='__main__':
    print(json.dumps(calculate(),indent=2))
