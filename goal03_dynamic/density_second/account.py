"""Combine the second-order-six return, rank-seven trial and their low feedback once."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_reprice'))
from cost import *
def run():
    base=read('density_reprice/checked')
    joint=read('density_patch/joint')
    inc=read('density_patch_exact/checked')
    assert joint['inputs']==['density_seven_low','density_second']
    assert joint['shared']['increment_center']==inc['center']
    six=F(read('density_second/checked')['residual']['negative'])
    seven=F(read('density_pair7/checked')['residual_negative'])+F(read('density_second/rise')['negative'])
    # Orthogonality of the combined low control's images at degrees 1:5, 6, 7.
    low=F(joint['shared']['increment_residual'])
    six+=F(inc['by_degree']['6']['negative'])
    seven+=F(inc['by_degree']['7']['negative'])
    fee=sqrt(F(read('density_high/summary')['bands']['144']['energy'])*(low**2+six**2+seven**2))
    c=F(inc['center'][0])
    baseline={k:F(x)+F(base['r6']) for k,x in base['lower'].items()}
    cap={k:charge.signed(y+c-fee)for k,y in baseline.items()}
    return dict(unit='1e-6',center_lo=charge.signed(c),low=charge.signed(low,True),six=charge.signed(six,True),
        seven=charge.signed(seven,True),fee=charge.signed(fee,True),lower=cap,
        unpriced='static octets, nonets, decets after v6,v7,w6 and histories with fewer than five uniform slots',
        full_sign=None,reopen=False,gate_D=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
