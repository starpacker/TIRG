"""All derivative terms including future gradients. One full bound per representation."""
from estimate import *
import json
def account():
    D=inputs()
    previous=load('orbit_new/account')
    J=load('grad_y/transfer')
    moments=load('collapse/moments')
    single=load('collapse/estimate')
    move=load('collapse/transport')
    two=load('collapse/two')
    st=F(previous['stationary'])
    result={}
    for tag,data,V in (('early',single,[F(r['variation'][1]) for r in two['rows']]),
                     ('moved',move,number(move['variation']))):
        grad=F()
        fee=F()
        marks={}
        details=[]
        for t,r,w in zip(two['rows'],single['rows'],V,strict=True):
            pair=t['pair']
            a,b=pair
            x,s,l,u=r['lags']
            assert pair==r['pair'] and x==t['x']+1
            assert s==x-t['t']-int(t['kind']=='t_high')
            assert 0<s<=x<=4
            table=next(row for row in J if F(row['max_lag'])==F(x,250))
            g=F(table['J_slope'][str(labels[b])][0]['slope'])
            z=rt(Q(3,D[a],x))
            for (key,pos),lag in zip(t['rem'],(l,u)):
                z*=up(Q(3,number(moments[keys[key]]['6']),lag),F(1,6))
            slope=min(F(table['history_slope'][pair]['slope']),6*g*z)
            # Commutator of multiplication by X_b with the generator has coefficient 2.
            w1=2*F(s,250)*slope*w
            w2=w*F(r['history'])
            grad+=w1
            fee+=w2
            marks[pair]=marks.get(pair,F())+w1+w2
            details.append(dict(variation=out(w),derivative=out(w1),drift=out(w2)))
        assert abs(fee-F(data['drift_upper']))<F('1e-12')
        main=F(data['common_upper'])
        result[tag]=dict(stationary=out(st),common=out(main),derivative=out(grad),drift=out(fee),
                       sector_upper=out(st+main+fee+grad),by_pair={k:out(v) for k,v in marks.items()},rows=details)
    assert F(result['moved']['sector_upper'])<F(previous['sector_upper'])
    return dict(gate_D=False,reopen=False,additional_risk='0',conditional_risk=previous['conditional_risk_unchanged'],
                excluded=['other sectors','full camera integral'],**result)
if __name__=='__main__':
    print(json.dumps(account(),indent=2))
