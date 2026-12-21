"""Check both the older current price and the polarized option using rational endpoints."""
from station import *
from review import tensor,scalar
def replay():
    s=F(read('density_high/summary')['bands']['144']['sigma'])
    C=F('1.02');R=F(144)
    delta=F(read('density_current/form')['B_upper'])/2-h.b
    w=F(read('density_current/gram')['w'])
    assert h.limits(R,C)<=s
    d=read('density_current/price')
    u={i:sqrt(h.r.prod(x,x))for i in range(1,5)for x in [{t:y for t,y in h.u.items()if t[-1]==i}]}
    U=F(read('density_current/verified')['weighted_U'])
    x=prod({**u,0:F(1)},{2:F(1)})
    trial=sqrt(max(h.xi.values())*h.Ug)+sqrt(U*sum(t*t for t in x.values()))
    assert trial<=F(d['trial_norm'])
    sig=h.limits(R,C)
    M=read('density_multiplier_t/checked')
    dual=sum(F(t)**2/(n*h.xi[k])for t,n,k in zip(M['units'][0],(6,24,12),(9,45,18)))
    t=read('density_current_check/checked')
    P=t['mixed_terms']
    data={}
    for key,dct in [('triangle',d),('mixed',t['price'])]:
        a=F(dct['alpha'])
        c=h.b+(1-h.eta)*R*(C-1)-2*a*h.a0+a*a*h.d0
        c+=delta*((1-a)**2+a*a*h.U0)
        l=2*a*sqrt(h.p2+2*delta*h.U1+delta**2*h.U0)
        y=delta+h.b-(1-h.eta)*R
        v=min(sig,l/(-2*y))if y<0 else sig
        b=2*(c+l*v+y*v*v)/w
        if key=='triangle':z=(sqrt(b)+trial*a)**2
        else:z=b+2*a*F(P['mixed'])-a*a*F(P['trial_lower'])
        charge=sqrt(z*dual)
        paid=charge+F(M['result']['T_ball'])+F(M['result']['T_center'])
        # This replay first rounds the two mixed inputs separately. It uses
        # a 15-place bound on z, but the original endpoint for the history.
        assert z<=(F(dct['joint_weighted']) if key=='triangle' else F('10.919995438606527'))
        assert paid<=F(dct['history'])
        data[key]=up(paid)
    return data
if __name__=='__main__':
    assert read('density_current_check/audit')==dict(gram=tensor(),form=scalar())
    assert read('density_current_check/checked')==run()
    print(json.dumps(replay(),indent=1))
