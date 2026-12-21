"""Verify every physical stationary column in the 132-coordinate sum."""
from setup_cols import *
import extend
assert Path(extend.__file__).resolve().parent==here
def fixed():
    coeff,control=expanded_space()
    trial=json.loads((home/'trial.json').read_bytes())
    assert list(control)==[bytes.fromhex(h) for h,x in trial]
    assert len(coeff)==132 and len(control)==1087
    return coeff,{bytes.fromhex(h):int(x) for h,x in trial}
def verify():
    result=extend.run(fixed)
    for label in ['previous_cap','partial_lower','margin_lower','success_if_ZI_below',
                  'corrected_margin_lower','eta_unweighted_strict_below','ZI_estimated','complete_sign']:
        result.pop(label)
    n=F(result['sobolev'])
    m=F(result['rms'])
    lo,hi=map(F,result['center'])
    fixed_E=read('density_resolve/split')['upper']
    e=F(fixed_E['E'])
    sigma=F(fixed_E['sigma'])
    assert e<F('542.246')
    debit=min(j.root(e)*n,m*sigma)
    result.update(energy_upper=str(fixed_E['E']),sigma_upper=str(fixed_E['sigma']),
                  fee_energy=j.upper(j.root(e)*n),fee_L2=j.upper(m*sigma),
                  interval_132=[j.lower(lo-debit),j.upper(hi+debit)])
    cases={}
    for label,delta in deltas().items():
        budget=delta+lo
        out={'before':j.lower(delta),'margin':j.lower(budget),
             'cap_energy':j.lower((budget/n)**2) if budget>0 else None,
             'remaining':j.lower(budget-debit)}
        cases[label]=out
    result.update(cases=cases,other_terms_unpriced=True,complete_sign=None)
    return result
if __name__=='__main__':print(json.dumps(verify(),indent=1))
