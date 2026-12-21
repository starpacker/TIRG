"""Exact translated-balls price, including a common high and low stationarity probe."""
from pathlib import Path
import json,sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'density_shared_cam'))
import paired as p
from paired import F,rt,up
from functools import cache
cost=list(map(F,p.read('density_mark_project/cost')['OU']['negative']))
@cache
def table():
    comp=json.loads((root/'response.json').read_bytes())
    low=comp['completion']
    Rz=F(comp['Rz'])+F(low['Rz'])
    base=list(map(F,low['series']))
    hi={(n,k):list(map(F,row))for n,k,*row in comp['high']}
    lift={n:F(comp['raising'].get(str(n),0))+F(low['raising'].get(str(n),0))for n in range(6,11)}
    shells={}
    for n in range(6,11):
        shells[n]=sorted({k for ns,k in hi if ns==n}|{k for src in (p.A0,p.cam['hist'])for k,a,b in src.get(str(n),[])})
    return Rz,base,hi,lift,shells
def assess(q,params,n=cost,scale=10**8):
    N=list(map(F,n))
    assert type(scale)==int and scale>=0
    b=F(scale,p.GRID)
    a,v,l,t,s,v1,t1,s1=[F(i,p.GRID) for i in params]
    old,receipt=p.evaluate(q,params,N)
    u=[1-a,(1-a)*l,(1-a)*t,(1-a)*s,a,a*t1,a*s1]
    Rz,base,hi,lift,shells=table()
    d0=b*b*base[7]+2*b*(Rz+sum(x*y for x,y in zip(u,base)))
    delta=d0;off=F();offsets=[]
    rows=p.center_bounds(l,t)
    for j,item in enumerate(rows):
        m=j+6
        sh=sorted({k for src in (p.A0,p.cam['hist'])for k,A,B in src.get(str(m),[])})
        assert len(item)==len(sh)
        oldrad={k:(1-a)*X[1]+a*abs(1+t1)*Y[1] for k,(X,Y)in zip(sh,item)}
        cap=sum(x*x for x in oldrad.values())
        diff=F()
        for k in shells[m]:
            v2,*vv=hi.get((m,k),(F(),))
            if vv:xy=(1-a)*(1+t)*vv[0]+a*(1+t1)*vv[1]
            else:xy=oldrad.get(k,F())*rt(v2)
            diff+=b*b*v2+2*b*xy
        nv=rt(cap+diff)+b*lift[m]
        delta+=diff+2*rt(cap+diff)*b*lift[m]+b*b*lift[m]**2
        off+=N[j]*nv
        offsets.append(up(nv))
    newrad=F(receipt['radius2'])+delta
    shared=rt(newrad*(sum(x*x for x in N)+F(q)/(a*p.p)))
    val=shared+off
    return val,dict(q=str(q),params=params,scale=scale,old=up(old),old_radius=receipt['radius2'],
                      radius2=up(newrad),offset=up(off),degrees=offsets,common=up(shared),total=up(val))
PARAMS=[100000000,0,0,0,0,-27539634,-8660706,7228191]
BETA=90_000_000
def price(q,n=cost):
    return assess(q,PARAMS,n,BETA)
def camera():
    _,d=price(0,[0]*5)
    return F(d["radius2"])/p.p
def proof():
    value=camera()
    assert value<F('1.457537')
    profiles={}
    for q in (220,260,320):
        z,r=price(q)
        zero,d=assess(q,PARAMS,cost,0)
        assert z<zero and abs(zero-p.evaluate(q,PARAMS,cost)[0])<F('1e-13')
        baseline={
            220:[77183788,-52573836,-15571468,-11334524,9589990,-28160187,-8809888,7386990],
            260:[81352263,-51850370,-16882305,-11177892,9424282,-27539634,-8660706,7228191],
            320:[86600771,-50909137,-18805617,-10982995,9218751,-26776534,-8477071,7033045]}[q]
        old,_=p.evaluate(q,baseline,cost)
        assert z<old
        r.update(prior_at_fitted_params=up(old))
        profiles[str(q)]=r
    return dict(Ncam=up(value),negative=[str(x) for x in cost],profiles=profiles)
if __name__=='__main__':
    ans=proof()
    dest=root/'checked.json'
    if '--write'in sys.argv:
        with dest.open('x')as f:json.dump(ans,f,indent=1);f.write('\n')
    assert ans==json.loads(dest.read_bytes())
    print('Ncam',ans['Ncam'])
    for q,r in ans['profiles'].items():print(q,r['prior_at_fitted_params'],r['total'])
