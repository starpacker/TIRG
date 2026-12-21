"""Retain the entire norm remainder on order nine and above."""
from center import *
from itertools import combinations_with_replacement
def run():
    sys0=system()
    credit=F(sys0['constant'])
    info=read('density_small_k/checked')
    budgets={F(j)/100:(F(a['budget'])-credit,F(a['u']))for j,a in info.items()}
    @cache
    def prices(high,low):
        # high = maximum possibly hit, low = minimum separated, in physical frequencies
        assert high or low
        def charge(k,u):
            t=[]
            if high:t.append(k+u/high)
            if low:t.append(1+k+(u-R)/low)
            return min(t)
        cost,k=min((y/charge(k,u),k)for k,(y,u)in budgets.items())
        return [up(cost),str(k)]
    kinetic=sorted(set(x//9 for x in K if x))
    bands=defaultdict(list)
    for n in (9,10):
        for z in range(n+1):
            if n-z==1:continue
            for slots in combinations_with_replacement(kinetic,n-z):
                r=sum(slots)
                if r%2:continue
                v=n*F('2.974')+9*r
                miss=(v-9*sum(slots[-3:])-2*F('2.974')>=R)
                for case in (f'{n},{z}',f'{n},all','Y>=3'if z>=3 else 'Y<=2','9,10 together'):
                    bands[case].append((v,miss))
    out={}
    for tag,w in bands.items():
        hi=max((v for v,b in w if not b),default=None)
        lo=min((v for v,b in w if b),default=None)
        small=max((v for v,b in w if v<R),default=None)
        out[tag]={'all':prices(hi,lo)}
        if small:out[tag]['below']=prices(small,None)
        if hi:out[tag]['max_possible']=str(hi)
        if lo:out[tag].update(min_miss=str(lo),separated=prices(None,lo))
    # Any raised order has at most three free new legs.
    cut=R+3*F('83.974')-F('2.974')
    global_price=prices(cut,cut)
    return dict(by_zero=out,all_nine_or_more=global_price,
                separated={str(k):prices(None,F(k))for k in (150,180,200,250,300,350,400,500,600,700,800)})
if __name__=='__main__':
    data=run()
    print(json.dumps(data,indent=1))
    if '--write'in sys.argv:
        with (here/'tail.json').open('x',encoding='ascii')as f:json.dump(data,f,indent=1);f.write('\n')
    else:assert data==read('density_outer/tail')
