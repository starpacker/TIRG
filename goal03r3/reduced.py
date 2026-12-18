"""Resolve hidden information loss on the rejection atom before returning to B."""
from pathlib import Path
import sys,json
import repaired
from repaired import F,rr,end,R,root,addpath,call
from mpmath import iv
def atom():
    addpath('weakdual/hidden')
    import atom_credit
    atom_credit.verify()
    iv.dps=45
    credit=end(atom_credit.adjustment())
    assert credit<0
    return dict(credit=credit)
def recompose(d,loss):
    d={k:dict(v) for k,v in d.items() if k not in ('kl','residual','tails')}
    orbit=d['orbit']
    # The two orientation gains are retained in the third branch.
    # Explicitly rule out subtracting from the uncorrected or single-gain branch.
    assert orbit['joint']<min(orbit['unprojected'],orbit['orientation'])
    j=orbit['joint']+loss['credit']
    assert j>0
    tv=R('3.26155e-8')
    cap=end(rr(j)/12+tv*(1+iv.log(2/tv)))
    assert 0<cap<orbit['kappa']
    orbit.update(joint_before_atom=orbit['joint'],kappa_before_atom=orbit['kappa'],
                 atom_credit=loss['credit'],joint=j,kappa=cap)
    print('joint after rejection, kappa',float(j),float(cap),flush=True)
    d['tails']=call('relief',d['t4']['even'],d['t4']['odd'],d['upper']['js']+cap)
    return repaired.compose(d)
def reduce(full):
    if full:d=repaired.calc()
    else:
        data=json.loads((root/'repaired.txt').read_text().splitlines()[-1])
        d={k:{i:F(x) for i,x in v.items()} for k,v in data.items()}
    loss=atom()
    return recompose(d,loss)
if __name__=='__main__':
    assert sys.argv[1:] in ([],['--full'])
    print(json.dumps(reduce('--full' in sys.argv),default=str))
