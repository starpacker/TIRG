"""Charge each distinct marked history with its own elapsed times."""
from reread import merged
from apply import load,out,sm,h,rt,F,comb,prod
from itertools import product
from functools import lru_cache
import json

def run():
    x=load('orbit_new/repriced')
    p=load('orbit_new/prices')
    old=load('tail/account')
    db=load('force_mode/checked')
    raw=load('six/kernel')
    proofs=[load('six_defect/history')['X_leg'],x['leg6_analytic'],load('stein/applied')['leg6_analytic']]
    K=dict(a=9,c=45,d=18)
    V=load('weighted_cv/checked')
    L=load('six_defect/lyap_price')
    B=merged()
    assert not h.directed.cache_info().currsize
    h.joint=lambda r,e: sm.interpolate(B[e],r)
    legs={}
    late={}
    dr={}
    res={}
    for a,k in K.items():
        key=str(k)
        legs[k]=[min(F(q[key][j]) for q in proofs) for j in range(5)]
        late[k]=[min(legs[k][j],sum(comb(2*j,b)*comb(6,m)*h.directed(2*j-b,0,b,0,m,6-m,k)
                                     for m in range(7) for b in range(2*j+1))) for j in range(5)]
        t=old['reverse_bounds'][key]['T2_weighted']
        v=[L['mode'][key][0]['upper']]+[V[key]['weighted'][str(j)]['upper'] for j in range(1,4)]
        res[a]=[min(rt(F(t[j])),rt(F(v[j]))+F(db[key]['U'][j])) for j in range(4)]
        dr[a]=[min(F(x['charges'][a]['Dminus2'][j]),(F(db[key]['R'][j])+2*res[a][j])**2)
               for j in range(4)]
    def Q(n,pay,lag):
        assert 0<=lag<=4
        return sum(comb(n,j)*(F(lag,250))**(n-j)*pay[j]*prod(h.A+4*r for r in range(j,n))
                   for j in range(n+1))
    @lru_cache(None)
    def leg(k,n,lag):
        return sm.up(Q(n,legs[k],lag) if lag else late[k][n],F(1,6))
    detail=[]
    s=F(x['stationary'])
    counts={a:[F(),F()] for a in K}
    for term in raw['details']:
        a=term['slot']
        lag=1+term['cell']
        rest=[((9,45,18)[i],0 if t==-1 else lag-t) for i,t in term['rem']]
        assert sorted([K[a]]+[k for k,t in rest])==[9,18,18,45]
        together=all(t==0 for k,t in rest)
        opts=[]
        for l in (2,3):
            D=Q(l,dr[a],lag)
            if together:
                opts.append((rt(D*F(p[a+str(12-2*l)]['upper'])),l,'orbit'))
            for n in product(range(5),repeat=3):
                if sum(n)+3*l!=18:continue
                v=prod(leg(k,i,t) for i,(k,t) in zip(n,rest))
                opts.append((rt(D)*v,l,''.join(map(str,n))))
        fee,l,kind=min(opts)
        y=fee*F(term['variation'][1])
        counts[a][int(together)]+=y
        detail.append(dict(label=a,max_steps=[lag]+[t for k,t in rest],l=l,legs=kind,
                           history_upper=out(fee),charge=out(y)))
        s+=y
    assert len(detail)==84 and s<F(x['sector_upper'])
    return dict(reopen=False,gate_D=False,additional_risk='0',conditional_risk_unchanged=x['conditional_risk_unchanged'],
                Y_leg6={k:list(map(out,v)) for k,v in late.items()},T_rms={k:list(map(out,v)) for k,v in res.items()},
                Dminus2={k:list(map(out,v)) for k,v in dr.items()},
                charges={k:list(map(out,v)) for k,v in counts.items()},
                stationary=x['stationary'],sector_upper=out(s),rows=detail)
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=2))
