"""Use the second orthogonality equation both for innovations and the large posterior fee."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
base=Path(__file__).resolve().parent
sys.path[:0]=[str(base.parent/x)for x in ('density_hist_cov','density_prefix_joint')]
from joint_price import refine,all_inputs,load,root,out
import price as pr
sys.modules.pop('joint_price')
sys.path.insert(0,str(base.parent/'density_stationary'))
from assemble import dec,ratio
def posterior(q2):
    # V=|U-P+A|². The previous four scalar support slopes use G=|2P|², Z=2A.
    ref=pr.combined()
    assert ref==load('density_prefix_joint/checked')
    values=load('density_hodge_second/checked')['P']
    T=pr.T
    charges={k:F(x)for k,x in ref['expenses'].items()}
    charges['explicit2']=4*pr.v*F(values['mu2'])
    charges['explicit4']=16*pr.k*F(values['mu4'])
    charges['residual']=pr.slope*q2
    return F(ref['JS_coefficient']),sum(charges.values()),{k:out(v)for k,v in charges.items()}
def total():
    prev=load('density_hidden_stein/movie')
    q2=F(load('density_hodge_product/checked')['Q'])**2
    x4=2*root(2*sum(F(z['four_sq'])for z in load('density_odd_center/center').values()))
    js,tail,charges=posterior(q2)
    by=prev['camera_KL_nats']
    rows={}
    ln4=4*sum(F(1,(2*i+1)*3**(2*i+1))for i in range(50))
    for k,d in by.items():
        x=all_inputs(k)
        assert x['T']==pr.T and 4*q2/3<x['B2']
        x.update(x2=F(),x4=x4,B2=4*q2/3,S=F())
        a=refine(**x)
        hist=F(a['history'])
        cur=F(prev['fees'][k]['current_only'])
        rate=hist+cur
        hi=F(out((js*rate+tail)*pr.T))
        assert F(d['I_0_ss'][0])<hi<F(d['I_0_ss'][1])
        rows[k]=dict(current=out(cur),positive=a['positive'],negative=a['negative'],history=out(hist),
            four_JS_rate=out(rate),main=out(js*rate*pr.T),tail=out(tail*pr.T),
            KL_upper=out(hi),necessary_restarts_20pct=-((-ln4*F(3,5)/hi)//1))
        d['I_0_ss'][1]=out(hi)
        for field,law in [('initial','I_0_start'),('direct','I_h_start')]:
            d[field][1]=dec(hi-F(d[law][0]),32)
    aa,bb=[list(map(F,by[k]['I_0_ss']))for k in 'AB']
    return dict(scope=prev['scope'],twice_visible_P_L4=out(x4),reverse_residual2=out(4*q2/3),
        tail_rate=out(tail),tail_charges=charges,JS_coefficient=out(js),fees=rows,camera_KL_nats=by,
        ss_contrast=ratio(aa,bb),prior_ss=prev['ss_contrast'],startup=prev['startup'],
        risk_with_earlier_comparisons_only=prev['risk_with_earlier_comparisons_only'],
        new_draws=0,gate_D=False,reopen=False,confirmation=False,status='INCONCLUSIVE')
if __name__=='__main__':
    z=total();print(json.dumps(z,indent=1))
    if (base/'movie.json').is_file():assert z==load('density_hodge_product/movie')
