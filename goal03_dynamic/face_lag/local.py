"""Sharper nonconstant prices for the signed early marginal."""
from project import *
cert=module('face_lag/bound')

def cell_cost(d,M):
    base,cut=load('free_mean/early'),load('common_mass/early')
    tab,g,cent=cert.budgets(d)
    slopes={F(t['max_lag'])*250:t['J_slope'] for t in load('grad_y_ext/slopes')}
    Q=sub.Q
    cell={}
    grad={}
    for i in order:
        key={'a':'9','d':'18','c':'45'}[i]
        for w in range(4*M):
            p=w//M
            a,b=F(w,M),F(w+1,M)
            old=abs(cent[i])
            def fee(x):
                powers=list(map(F,x[i]['powers']))
                powers[-1]-=old
                assert min(powers)>=0
                return Q(3,powers,b,a)+old
            cell[i,w]=tuple(min(r,fee(t)) for r,t in zip(tab[i,p],(base,cut),strict=True))
            slope=min(F(row[key]['slope']) for s,row in slopes.items() if s>=b)
            ref=F(slopes[p+1][key]['slope'])
            assert 0<slope<=ref
            grad[i,w]=g[i,p]*slope/(ref*(p+1))
    return cell,grad

def replay(d,params,tables,alpha,M=8):
    origin,base,tab,g,cent=tables
    acc={k:v.copy() for k,v in origin.items()}
    for v,(x,y,moves,e) in zip(alpha,base,strict=True):
        a=F(v,10**12)
        assert 0<=a<=1
        for key,vec in moves.items():
            acc[key]=[w+a*z for w,z in zip(acc[key],vec,strict=True)]
    old=cert.replay(tables,alpha,d,params,M)
    cell,grad=cell_cost(d,M)
    force=gradient=F()
    for p in range(4):
        for u,c in enumerate(zip(*(sub.dyadic(acc[i,p],M) for i in order),strict=True)):
            for row in zip(*c,strict=True):force+=cert.comb.minimum(cell,p*M+u,row)
        for i in order:
            for u,c in enumerate(sub.dyadic(origin[i,p],M)):
                w=p*M+u
                for n,x in enumerate(c):
                    z=F(22*w+n+1,22*M)
                    gradient+=grad[i,w]*z*abs(x)
    force/=M*21
    gradient/=M*21
    delta=F(old['force_new'])+F(old['gradient'])-F(2,10**20)-force-gradient
    assert delta>0
    return dict(subcells=M,prior=old['sector_upper'],force=m.out(force),gradient=m.out(gradient),
                sector_upper=m.out(F(old['sector_upper'])-delta))

def run():
    d=load('free_mean/prices')
    params=load('free_mean/controls')
    tables=cert.prepare(d,params)
    a=load('face_lag/alpha')
    final=replay(d,params,tables,a)
    assert final['prior']==load('face_lag/checked')['full']['sector_upper']
    return dict(full=final,no_transfer=replay(d,params,tables,[0]*344))
if __name__=='__main__':print(json.dumps(run(),indent=1))
