"""Apply signed blocks to the complete equal-time bill.  Units are 10^6 F."""
from pathlib import Path
import importlib.util as util
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_signed_check'))
from audit import bounds,check
s=util.spec_from_file_location('budget_z',here.parent/'density_budget/joint.py')
b=util.module_from_spec(s)
s.loader.exec_module(b)
F,hi,lo,sqrt=b.F,b.hi,b.lo,b.sqrt
def result():
    raw=check(here,18)
    assert raw==b.read('density_signed_check/bound18')
    stats,rows,depth,costs=bounds(here,18)
    rep='after_returns'
    fee=tuple(costs[n]['upper'] for n in (9,10))
    z=b.ledger(rep,fee)
    u=b.ledger(rep,tuple(costs[n]['lower'] for n in (9,10)))
    cross=2*sum(v for (m,r,s,k),v in rows.items() if r!=s)
    ab=costs[9]['square_error']
    # Cross error for the selected part uses that every path is in the signless sum.
    # Bound the omitted mixed product by the corresponding nonnegative self norms.
    from audit import band
    rem=[band(18,9,i)[1]for i in (7,8)]
    a,c=[sqrt(sum(v for (m,r,s,k),v in rows.items()if m==9 and r==s==h)+ab) for h in (3,2)]
    extra=2*(a*rem[1]+c*rem[0]+rem[0]*rem[1])
    q=sum(x*x for x in fee)
    p=sum(F(x)**2 for x in b.read('density_budget/checked')[rep]['negative'][:4])
    E=F(z['total_energy'])
    caps={}
    for label,var in z['without_9_10'].items():
        def lower(e):return F(var)+sqrt(E*p)-sqrt((E-e)*p)-sqrt(e*q)
        left=F(0);right=F(z['high_energy'])
        assert right<E*q/(p+q)and lower(right)<0<lower(0)
        for _ in range(74):
            mid=(left+right)/2
            if lower(mid)>0:left=mid
            else:right=mid
        caps[label]=lo(left)
    return dict(records=sum(a['entries']for a in stats.values()),
        double_mixed_selected=[lo(cross-ab),hi(cross+ab)],
        double_mixed_all=[lo(cross-ab-extra),hi(cross+ab+extra)],
        signed=z,ideal_price_floor=lo(F(u['joint_charge'])-F(1,10**18)),
        diagnostic_energy_for_partial_zero=caps)
if __name__=='__main__':print(json.dumps(result(),indent=1))
