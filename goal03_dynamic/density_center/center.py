"""Use the physical one-power Fisher information in the two-power energy form."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_band'))
from limits import *
def run():
    a=read('density_score_bound/checked')
    I=F(read('density_gauge/checked')['I_upper'])
    eta=F(read('density_gauge/candidate')['lam'])/2
    b=(1-eta)*I
    k=read('density_band/checked')['source']
    R,C=F(k['R']),F(k['C'])
    ell=1-eta-b/R
    assert ell>0
    m=read('density_select/refitted')
    w=read('signed_caps/checked')
    lower={'359':F(w['ordinary']['partial_lower'])*10**6}
    lower.update({u:F(x['partial_lower'])*10**6 for u,x in w['additional'].items()})
    assert lower['72']==F(m['partial_lower'])
    def solve(v):
        assert 0<v<b
        t=1-v/b
        E=(b*C-b*t*t)/ell
        Z=C+E/R
        assert (1-eta)*E-b*(Z+t**2-2*t)==2*t*v
        assert b*Z-(1-eta)*E==b*t*t
        p=F(m['center'][0]);q=F(m['sobolev'])*root(E)
        assert lower['72']+p==F(m['margin_lower'])
        return dict(V_upper=upper(v),shift=str(t),energy_upper=upper(E),Z_upper=upper(Z),
                sigma_upper=upper(root(Z-1)),fee_upper=upper(q),
                component_lower={u:floor(d+p-q) for u,d in lower.items()})
    v=F(a['V_upper'])
    assert v*2>=F(a['D2'])-F(a['velocity2_lower'])
    rows=dict(triangle=solve(F(a['direct_D2'])/2),
              cross=solve(F(a['D2'])/2),cross_and_velocity=solve(v))
    assert all(F(y['component_lower']['359'])>0 for y in rows.values())
    return dict(I=str(I),eta=str(eta),b=str(b),ell=str(ell),rows=rows,
              unit='1e-6 of E[O_Sigma]/h^2',full_sign=None,reopened=False,gate_D=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
