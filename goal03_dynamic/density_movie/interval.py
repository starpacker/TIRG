"""Combine observation-prefix inequalities for the original stationary five-frame law."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
from math import ceil
from decimal import Decimal as D
root=Path(__file__).resolve().parent
for x in ('density_stationary','density_history_filter'):sys.path.insert(0,str(root.parent/x))
from assemble import ratio,readfile,dec
from rate import combined,history,T,tail
def combine():
    old=readfile('density_stationary/checked')
    vis=readfile('density_visible_flow/prices')
    stats=readfile('density_history_filter/joint')
    cuts=readfile('density_prefix_cut/checked')
    assert T==F(cuts['T'])==F(2,125)
    caps={};ss={}
    def Dpair(x):return [dec(x[0],30,True),dec(x[1],30)]
    for k,s in stats.items():
        p,n=map(F,s['norm4sq'])
        assert p==F(s['plus']['norm4_squared'])and n==F(s['minus']['norm4_squared'])
        h=history(p,n,F(tail['tau2'])/3)[2]
        assert h<=F(s['history'])
        R,j=combined(p,n,F(vis[k]['projected_U']))
        simple=T*R+F(tail['tail'])
        table=sorted((T*(R/(1-F(x))+F(v)),x)for x,v in cuts['rates'].items())
        U,a=table[0]
        U=F(dec(U,23))
        before=old['camera_KL_nats'][k]
        L,b=map(F,before['I_0_ss'])
        assert U<simple<b
        ss[k]=[L,U]
        def difference(name):
            x,y=map(F,before[name])
            return Dpair((L-y,U-x))
        # Bayes error <= 1/5 implies binary divergence >= (3/5)log 4.
        crit=F(3,5)*(F(D(4).ln())-F(1,10**60))
        caps[k]=dict(visible_now=vis[k]['static'],history=dec(h),worst_cell=j,
                    four_JS_rate=dec(R),unthresholded=dec(simple),a=a,
                    JS_term=dec(T*R/(1-F(a))),tail_term=dec(T*F(cuts['rates'][a])),
                    stationary=Dpair((L,U)),prior=Dpair((L,b)),initial=difference('I_0_start'),
                    direct=difference('I_h_start'),improvement=dec(b/U,10,True),
                    independent_restart_lower_20pct=ceil(crit/U))
    cost=ratio(ss['A'],ss['B'])
    return dict(scope='continuous stationary, original .016 five-frame exposure only',
            stationary=caps,ss_contrast=cost,previous=old['ss_contrast'],startup=old['startup_contrast'],
            risk_with_comparisons=old['conditional_failure_including_comparisons'],confirmation=False,
            new_draws=0,gate_D=False,reopen=False,status='INCONCLUSIVE')
if __name__=='__main__':
    x=combine();print(json.dumps(x,indent=1))
    if (root/'latest.json').exists():assert readfile('density_movie/latest')==x
