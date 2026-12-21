"""Original physical-generator test with a visible projection and matching shell counts."""
import sys
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'current_cv'))
from control import F,K,build,price,fmt,json
from shift import shifted,oriented,adj
sys.path.insert(0,str(root.parent/'channel'))
from rescale import adjust
from copy import deepcopy
assert __debug__
shells=(9,18,45)
f={t:F(2,K.count(t)) for t in shells}
original={k:deepcopy(getattr(adj,k)) for k in ('D','J','H','h','d','ratio')}

def linear(d,diag,r,sign,z):
    cap=F('.086788')
    slope=intercept=F()
    for key,(cost,eps) in d['higher'].items():
        power={'-2':1,'2':F(1,2),'n3j2':F(1,2),'n3j3':F(1,2),'3':F(3,8)}.get(key,0)
        e=F(eps)*F('.247')**2
        m=int(8*power)
        assert m==8*power
        a=F(cost)*power*z**(m-8)/(cap+e)
        slope+=a
        intercept+=a*e+F(cost)*(1-power)*z**m
    t=r/(2*slope)
    center=F(diag['R1_center'][1]) if sign==1 else -F(diag['R1_center'][0])
    first=(F(diag['intercept'])/(2*t)+F(diag['quadratic'])*t*10**12/2+
           (center+F(diag['delta_N2_correction']))*10**6)
    value=sign*d['const']+first+intercept
    return value,dict(z=str(z),slope=fmt(slope,-1),t=fmt(t,-1),
                       first=fmt(first,-1),other=fmt(intercept,-1))

def one(weights):
    for k,v in original.items():setattr(adj,k,v)
    w=[weights.get(t,F()) for t in K]
    rows,c,d=build(w)
    d.update(price(rows,c))
    v=oriented(rows)
    r,H,b=F('.19'),F(14),F('1.67')
    diag=shifted(rows,r,H,b)
    a=dict(const=c,higher=adjust(d['higher'],v))
    def endpoint(sign):
        val,detail=min((linear(a,diag,r,sign,F(t,200)) for t in range(110,251)),key=lambda u:u[0])
        return fmt(sign*val,-sign),detail
    lo,low=endpoint(-1)
    hi,high=endpoint(1)
    return dict(weights={k:str(t) for k,t in weights.items()},lower=lo,upper=hi,
                test=d,oriented=v,adjusted=a['higher'],lower_calc=low,upper_calc=high,
                mixed={t:diag[t] for t in ('intercept','quadratic','R1_center','delta_N2_correction')})

def run():
    return dict(visible=one(f),shell={k:one({k:F(1)}) for k in shells},
                cross={str(g):one({k:t*(t-2*g) for k,t in f.items()})
                     for g in (F(),F(1,24),F(1,12),F(1,6),F(1,3))})

if __name__=='__main__':print(json.dumps(run(),indent=1))
