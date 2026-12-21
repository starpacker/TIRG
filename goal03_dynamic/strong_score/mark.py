"""Angular tangent prices at each power under the new radial estimates."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'mark_drift'))
import forward as d
for k,row in d.read('burn_stein/transfer.json').items():
    i=int(k)
    d.radius[i]=min(d.radius[i],F(row['s'])**i)
    d.energy[i]=min(d.energy[i],F(row['gradient']))
assert not d.charge.cache_info().currsize
def run():
    fixed=None if '--propose' in sys.argv else d.read('strong_score/mark.json')
    result={}
    for slot,k in enumerate(d.K):
        base,groups=d.slots(slot,'D')
        rows={}
        for r,x in groups.items():
            p=d.proposal(x) if fixed is None else fixed[str(k)]['groups'][str(r)]['params']
            rows[r]=dict(params=p,**d.certify(x,p))
        tot=sum(F(v['upper']) for v in rows.values())
        ref=F(d.read('early_gauss/checked.json')['adc'[slot]]['transverse'])
        assert tot<=ref
        result[k]=dict(transverse=d.out(tot),old=d.out(ref),groups=rows)
    return result
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
