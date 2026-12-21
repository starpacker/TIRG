"""Combine sufficient conditions with the existing two stationary spectral certificates."""
from pathlib import Path
from fractions import Fraction as F
import json
here=Path(__file__).resolve().parent
def read(p):return json.loads((here.parent/(p+'.json')).read_bytes())
def low(x):
    assert x>=0
    t=int(x*10**17)
    return f'{t//10**17}.{t%10**17:017d}'
def run():
    output={}
    for name in ['checked','extended','refitted']:
        row=read('density_select/'+name)
        margin=F(row['margin_lower'])
        h=F(row['sobolev'])
        M=F(row['rms'])
        cap=min(F(row['success_if_ZI_below']),(margin/h)**2)
        out={}
        for f in ['checked','higher']:
            spec=read('spectral_gap/'+f)
            R,C=F(spec['R']),F(spec['C'])
            s=cap/(C+cap/R)
            direct=R*(1-C/(1+(margin/M)**2))
            assert C>=1 and 0<s<R and C*s/(1-s/R)==cap
            out[str(R)]={'C':str(C),'I_strict_below':low(s),
                    'direct_L2_I_strict_below':low(direct)}
        output[name]=dict(ZI_strict_below=low(cap),sigma_strict_below=low(margin/M),
            spectral=out,energy_bounded=False)
    return output
if __name__=='__main__':print(json.dumps(run(),indent=1))
