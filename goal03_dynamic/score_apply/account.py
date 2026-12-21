"""All previous lag kernels kept fixed. Re-evaluate every physical price."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'collapse'))
from estimate import *
def run():
    s=load('score_apply/static')
    D={k:number(v) for k,v in s['Dminus2'].items()}
    M=s['moments']
    slopes={F(v['max_lag']):v for v in load('grad_y_ext/slopes')}
    high=load('force_review/high2')
    one=load('pair_force/one')
    two=load('pair_force/direct')
    single=load('orbit_new/prices')
    base=load('collapse/account')
    move=load('collapse/transport')
    old=load('collapse/paired')
    fees=load('collapse/two')
    stat=F(base['moved']['stationary'])
    main=F()
    rows=[]
    for key,t in move['base'].items():
        i=key[0]
        k=str(labels[i])
        d=int(key[1])+1
        J=number(M[k]['0'])
        early=F()
        for m in range(4):
            z=min(rt(D[i][n]*J[2*m-n]) for n in range(5) if 0<=2*m-n<=4)
            early+=z*comb(3,m)*F(d,250)**(3-m)*prod(h.A+4*r for r in range(m,3))
        late=min(rt(Q(n,D[i],d)*F(single[i+str(12-2*n)]['upper'])) for n in (2,3))
        subtotal=min(F(t['early_cost']),early*F(t['early_variation']))+min(F(t['late_cost']),late*F(t['late_variation']))
        main+=subtotal
        rows.append(dict(label=key,early=out(early),late=out(late),cost=out(subtotal)))
    drift=gradient=F()
    pairs=[]
    for idx,(b,t) in enumerate(zip(base['moved']['rows'],fees['rows'],strict=True)):
        i,j=t['pair']
        k=str(labels[j])
        w=F(b['variation'])
        p=t['x']+1
        q=p-t['t']-int(t['kind']=='t_high')
        rem=[('acd'[r],keys[r],q if a<0 else p if not a else p-a,a<0) for r,a in t['rem']]
        f=rt(Q(4,D[i],p))
        opts=[up(Q(1,number(high[k]['4']),q),F(1,4))*prod(
             up(Q(3,number(M[m]['8']),r),F(1,8)) for a,m,r,g in rem)]
        if all(z[-1] for z in rem):
            opts.append(rt(Q(2,[F(v['upper']) for v in two[i+j]],q)))
        for b0,(a,m,r,together) in enumerate(rem):
            if not together:continue
            _,key,d,_=rem[1-b0]
            opts.append(up(Q(1,[F(v['upper']) for v in one[j+a]],q),F(1,3))*
                        up(Q(4,number(M[key]['6']),d),F(1,6)))
        u=min(F(old['moved']['drift_rows'][idx]),f*w*min(opts))
        B=F(slopes[F(q,250)]['J_slope'][k]['slope'])
        g=rt(Q(3,D[i],p))*prod(up(Q(3,number(M[m]['6']),r),F(1,6)) for a,m,r,z in rem)
        v=min(F(b['derivative']),12*F(q,250)*B*g*w)
        pairs.append(dict(pair=i+j,drift=out(u),gradient=out(v)))
        drift+=u
        gradient+=v
    assert len(rows)==12 and len(pairs)==344
    total=stat+main+drift+gradient
    assert total<F(old['moved']['sector_upper'])
    return dict(gate_D=False,reopen=False,stationary=out(stat),common=out(main),gradient=out(gradient),
                drift=out(drift),sector_upper=out(total),before=old['moved']['sector_upper'],
                endpoints=rows,pairs=pairs)
if __name__=='__main__':print(json.dumps(run(),indent=2))
