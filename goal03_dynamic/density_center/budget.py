"""Use the deterministic polynomial form bound; keep all four risk options."""
from center import *
def pay(E):
    m=read('density_select/refitted')
    w=read('signed_caps/checked')
    old={'359':w['ordinary'],**w['additional']}
    q=F(m['sobolev'])*root(E)
    p=F(m['center'][0])
    return dict(energy_upper=upper(E),fee_upper=upper(q),
            lower={k:floor(10**6*F(v['partial_lower'])+p-q) for k,v in old.items()})
def final():
    x=read('density_resolve/split')['upper']
    y=pay(F(x['E']))
    assert F(y['lower']['359'])>F('2.69')
    return dict(unit='1e-6 of E[O_Sigma]/h^2',bounds=y,
                Z_upper=x['Z'],sigma_upper=x['sigma'],
                known_nonconstant_terms=92,full_sign=None,gate_D=False)
if __name__=='__main__':print(json.dumps(final(),indent=1))
