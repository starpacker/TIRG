"""Combine the physical observation bounds; carry startup and steps separately."""
from budget import *
sys.path.insert(0,str(dest.parent/'density_stationary'))
from assemble import ratio,dec
def total():
    old=read('density_hodge_product/movie')
    fees=read('density_history_shell/joint')
    camera=old['camera_KL_nats']
    costs={}
    curves=read('density_tail_transport/checked')
    lo4=4*sum(F(1,3**(2*i+1)*(2*i+1))for i in range(60))
    for k,d in camera.items():
        line=fees['result'][k]['best']
        v=F(line['total'])
        rates={t:T*(v*F(a['J'])+F(a['tail_rate']))for t,a in curves.items()}
        t=min(rates,key=rates.get)
        hi=F(fmt(rates[t]))
        assert F(d['I_0_ss'][0])<hi<F(d['I_0_ss'][1])
        costs[k]=dict(best=line,four_JS_rate=fmt(v),cut=t,tail=fmt(T*F(curves[t]['tail_rate'])),
            main=fmt(T*v*F(curves[t]['J'])),upper_by_cut={z:fmt(r)for z,r in rates.items()},
            KL_upper=fmt(hi),necessary_restarts_20pct=ceil(F(3,5)*lo4/hi))
        d['I_0_ss'][1]=fmt(hi)
        for name,other in [('initial','I_0_start'),('direct','I_h_start')]:
            d[name][1]=dec(hi-F(d[other][0]),32)
    a,b=[list(map(F,camera[k]['I_0_ss']))for k in 'AB']
    sa=F(read('density_static_lift/checked')['A']['current_only'])
    sb=F(read('density_tri_velocity/tight')['instantaneous_lower'])
    lagA=F(read('density_odd_audit/checked')['1']['alt_A_upper'])
    lagB=F(read('density_tri_velocity/tight')['lower'])
    return dict(scope=old['scope'],instantaneous_B_over_A_lower=dec(sb/sa,14,True),
        h004_B_over_A_lower=dec(lagB/lagA,14,True),fees=costs,camera_KL_nats=camera,
        ss_contrast=ratio(a,b),prior_ss=old['ss_contrast'],startup=old['startup'],
        risk_with_earlier_comparisons_only=old['risk_with_earlier_comparisons_only'],
        new_draws=0,gate_D=False,reopen=False,confirmation=False,status='INCONCLUSIVE')
if __name__=='__main__':
    obj=total()
    print(json.dumps(obj,indent=1))
    if (dest/'movie.json').is_file():assert obj==read('density_history_shell/movie')
