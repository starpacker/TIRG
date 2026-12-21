"""Replace the original K00 and 12 static terms by a deterministic control."""
from pathlib import Path
import sys,json
site=Path(__file__).resolve().parent
sys.path.insert(0,str(site.parent/'density_fenchel'))
import charge as f
from charge import F,read,upward,downward,root
assert __debug__
def high(case,checked):
    source=read('density_triad/high')
    if checked:
        ref=read('density_triad_check/forward')
        assert ref['scale']==source['scale']==10**50
    out=[]
    for j,q in enumerate(source['results']):
        n=q['n'];idx=int(case=='combined')
        assert n==6+j
        if checked:
            x=ref['entries'][case][j]
            assert x==[n,*q['counts'][:2],q['counts'][2+idx],q['square'][idx]]
        out.append(root(F(q['square'][idx],source['scale'])))
    return out
def run(trial=None,checked=True):
    baseline=read('density_triad_check/audit')
    E=F(read('density_outer/combined')['normalization']['energy'])
    u=root(E)
    out={}
    for case,z in baseline.items():
        x,y=high(case,checked)
        r=F(z['increment_residual'])
        a=root(r*r+x*x+y*y)
        assert a<F(z['negative'])
        lo,hi=map(F,z['increment_center'])
        out[case]=dict(six=upward(x),seven=upward(y),negative=upward(a),stationary=[downward(lo-u*a),upward(hi+u*a)])
    data=f.assemble()
    total=data[-1]
    t6,t7=high('combined',checked)
    total[6]+=t6;total[7]+=t7
    out['costs']={str(i):upward(q) for i,q in total.items()}
    for side,name in ((-1,'lower'),(1,'upper')):
        param=f.trial(data,side)if trial is None else trial[name]['parameters']
        _,out[name]=f.price(data,side,param)
    tiny=u*(F(read('density_budget/checked')['after_returns']['negative'][0])+F(baseline['combined']['increment_residual']))
    error=tiny+F(read('density_reprice/checked')['amplitude_error'])+F(read('density_current_delta/account2')['history'])
    center=list(map(F,read('density_cycle/lower')['combined_center']))
    la,ha=map(F,baseline['combined']['increment_center'])
    lb=la+center[0]+F(out['lower']['objective'])-error
    ub=ha+center[1]+F(out['upper']['objective'])+error
    out.update(remaining_low=upward(tiny),external_charge=upward(error),central=[downward(la+center[0]),upward(ha+center[1])],
               partial=[downward(lb),upward(ub)],unit='1e-6 F',ordinary_slots='at least five',unknown='fewer than five ordinary uniform slots',
               full_sign=None,reopen=False,gate_D=False)
    return out
if __name__=='__main__':
    store='--write'in sys.argv
    path=site/'ledger.json'
    ref=None if store or '--pilot'in sys.argv else json.loads(path.read_bytes())
    ans=run(ref,'--pilot'not in sys.argv)
    print(json.dumps(ans,indent=1))
    if store:
        assert '--pilot'not in sys.argv
        with path.open('x',encoding='ascii')as h:json.dump(ans,h,indent=1);h.write('\n')
    elif ref is not None:assert ans==ref
