"""Read-only comparison with the earlier profile. Uses its printed decimals."""
from decimal import Decimal
from pathlib import Path
from fractions import Fraction as F
import json

folder=Path(__file__).resolve().parent
if __name__=='__main__':
    cert=json.loads((folder/'checked.json').read_bytes())
    profile=json.loads((folder.parent/'density_all_pre/profile.json').read_bytes(),parse_float=Decimal)
    assert cert['groups'].keys()==profile['groups'].keys()
    prev=F(0)
    for group,bounds in cert['groups'].items():
        gamma=F(profile['groups'][group]['gaussian_projection'])
        prev+=gamma
        delta=max(abs(gamma-F(x))for x in bounds)
        print(group,bounds,float(delta))
        assert delta<F('2.5e-13')
    err=max(abs(prev-F(x)) for x in cert['total'])
    assert err<F('3e-13')
    print('Total previous',float(prev),'absolute discrepancy <=',float(err))
