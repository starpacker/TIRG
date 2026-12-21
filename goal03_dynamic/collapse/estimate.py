"""Price common products and double-drift terms in the full marked history."""
from moments import F,load,out,sm,h,prod,comb,cache,up
from weighted import rt
labels=dict(a=9,c=45,d=18)
keys=['9','45','18']
def Q(n,pay,lag):
    assert 0<=lag<=4
    return sum(comb(n,j)*(F(lag,250))**(n-j)*pay[j]*prod(h.A+4*r for r in range(j,n))
               for j in range(n+1))
def number(p):return list(map(F,p))
def inputs():
    R=load('force_review/rms')
    L=load('weighted_cv/checked')
    v4=load('collapse/velocity')
    old=load('orbit_new/account')
    D={}
    for a,k in labels.items():
        s=str(k)
        v=[F(load('six_defect/lyap_price')['mode'][s][0]['upper'])]
        v+=[F(L[s]['weighted'][str(j)]['upper']) for j in range(1,4)]+[F(v4[s]['upper'])]
        D[a]=[]
        for n in range(5):
            opts=[(F(R[s]['D'][n])+2*rt(v[n]))**2]
            if n<4:
                opts+=[(F(R[s]['R'][n])+2*F(old['T_rms'][a][n]))**2,F(old['Dminus2'][a][n])]
            D[a].append(min(opts))
    return D

def run():
    D=inputs()
    moments=load('collapse/moments')
    single=load('collapse/kernels')['forward']
    pair=load('collapse/two')
    main={}
    common=F()
    for a,k in labels.items():
        J=number(moments[str(k)]['0'])
        res=[]
        for l,t in enumerate(single[a]['rows'],1):
            # E D_i^- J_i P_{h lag} |Y|^6 . Distribute each term of Q_3 separately.
            f=F()
            for m in range(4):
                g=min(rt(D[a][n]*J[2*m-n]) for n in range(5) if 0<=2*m-n<=4)
                f+=g*comb(3,m)*F(l,250)**(3-m)*prod(h.A+4*r for r in range(m,3))
            res.append(dict(history=out(f),charge=out(f*F(t['variation'][1]))))
            common+=f*F(t['variation'][1])
        main[a]=res
    drift=F()
    prices={}
    extra=load('force_review/high2')
    rows=[]
    for t in pair['rows']:
        a,b=t['pair']
        x,n=t['x'],t['t']
        dx=x+1
        dt=x-n+int(t['kind']!='t_high')
        r=[(keys[i],dx if z==0 else dt if z<0 else x+1-z) for i,z in t['rem']]
        assert sorted([labels[a],labels[b]]+[int(k) for k,l in r])==[9,18,18,45]
        s=str(labels[b])
        d=rt(Q(4,D[a],dx))
        p=up(Q(1,number(extra[s]['4']),dt),F(1,4))
        g=prod(up(Q(3,number(moments[k]['8']),l),F(1,8)) for k,l in r)
        y=d*p*g
        cost=y*F(t['variation'][1])
        drift+=cost
        prices[t['pair']]=prices.get(t['pair'],F())+cost
        rows.append(dict(pair=t['pair'],lags=[dx,dt]+[l for k,l in r],history=out(y),charge=out(cost)))
    return dict(Dminus2={k:list(map(out,v)) for k,v in D.items()},main=main,common_upper=out(common),
                drift_upper=out(drift),by_pair={k:out(v) for k,v in prices.items()},
                excluded=['all gradient terms','static contribution','other sectors'],rows=rows)
if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=2))
