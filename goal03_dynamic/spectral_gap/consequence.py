"""Only implications of a putative energy upper bound. No numerical estimate of I."""
import json
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
def data(f):return json.loads((here.parent/(f+'.json')).read_bytes())
def below(x):
    n=int(x*10**15)
    return f'{n//10**15}.{n%10**15:015d}'
def result():
    t=F(data('cubic_control/gram')['rows']['current']['success_if_sigma_below'])
    out={}
    for f in ('checked','higher'):
        row=data('spectral_gap/'+f)
        R,C=F(row['R']),F(row['C'])
        I=R*(1-C/(1+t*t))
        assert C>=1 and C/(1-I/R)==1+t*t
        out[str(R)]=dict(C=str(C),if_normalized_energy_below=below(I),
                   gives_sigma_below=str(t),energy_measured=False)
    return out
if __name__=='__main__':print(json.dumps(result(),indent=1))
