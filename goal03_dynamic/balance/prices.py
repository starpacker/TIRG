"""Construct true-process prices per unit kernel, with no use of the old variation."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
for name in ('joint','score_apply','collapse'):
    sys.path.insert(0,str(here.parent/name))
import static as st
import lag as l
from estimate import F,load,rt,out,number,labels,keys,h,comb,prod,Q,up
from functools import cache
def compute():
    before=load('joint/lag')
    near=load('early_gauss/checked')
    assert len(before['rows'])==344
    S=load('grad_y_ext/slopes')
    slopes={F(v['max_lag']):v['J_slope'] for v in S}
    pairs=[]
    for t,w in zip(load('collapse/two')['rows'],before['rows'],strict=True):
        i,j=t['pair']
        x=t['x']+1
        r=x-t['t']-int(t['kind']=='t_high')
        rem=[('field','acd'[k],r if d<0 else x-d) for k,d in t['rem']]
        rev=('rev',i,x)
        options=[(rev,('fwd',j,r),*rem)]
        together=[a for a,(_,z) in enumerate(t['rem']) if z==-1]
        if len(together)==2:options.append((rev,('force2',i+j,r)))
        for a in together:options.append((rev,('force1',j+rem[a][1],r),rem[1-a]))
        g=tuple(map(tuple,w['groups']))
        assert g in options
        weights=[(a,p,y,F(v)) for a,p,y,v in w['weights']]
        assert all(v>0 and 0<=a<len(g) for a,p,y,v in weights)
        assert all(sum(v for a,p,y,v in weights if a==m)==1 for m in range(len(g)))
        assert sum(v/p for a,p,y,v in weights)==1 and sum(y*v/p for a,p,y,v in weights)==3
        d=prod(up(l.values(*g[a])[p,y],v/p) for a,p,y,v in weights)
        B=F(slopes[F(r,250)][str(labels[j])]['slope'])
        grad=12*F(r,250)*B*rt(Q(3,number(l.D[i]),x))*prod(
              up(Q(3,number(l.M[str(labels[m])]['6']),u),F(1,6)) for _,m,u in rem)
        pairs.append(dict(drift=out(d),gradient=out(grad)))
    prices={}
    cap={}
    for p in range(4):
        b=[]
        for i,k in labels.items():
            vs=l.M[str(k)]
            s,a=number(vs['2']),number(vs['0'])
            b.append([min(rt(s[j]*a[2*m-j]) for j in range(5) if 0<=2*m-j<=4) for m in range(4)])
            row=next(t for t in before['endpoints'] if t['label']==i+str(p))
            late=F(row['late'])
            for j in (2,3,4):
                J=F(st.mm.weighted(st.mm.K.index(k),0,6-j,True))
                late=min(late,rt(Q(j,number(l.D[i]),p+1)*J))
            w=near[i]['rows'][p]
            prices[i+str(p)]=dict(early=row['early'],late=out(late),radius=w['radius'],center=near[i]['force_center'])
        cap[str(p)]=out(Q(3,[min(r) for r in zip(*b)],p+1))
    return dict(labels=prices,common=cap,pairs=pairs)
if __name__=='__main__':
    assert __debug__
    print(json.dumps(compute(),indent=1))
