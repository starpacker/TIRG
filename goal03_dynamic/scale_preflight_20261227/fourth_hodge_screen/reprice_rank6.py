"""Original third score ball with exact signed rank-six outgoing rows, no other changes."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path[:0]=['/tmp/tirg-active/goal03_dynamic/density_hodge_second','/tmp/tirg-restore-addons/goal03_dynamic/density_hodge_product']
import euclid_full_residual as er
d=json.load(open('/tmp/tirg-certificate-20261226/euclid_combined_residual_bins.json'))
z=json.load(open(here/'exact_rank6.json'))
assert z['counts']==[2361188,112032328]
# Verify aggregate norm and every subset-size total; preserve other ranks.
assert [sum(m for k,m,n in row) for row in z['R']] == [__import__('math').comb(6,j)*sum(m for k,m,n in z['R'][0])for j in range(7)]
d['bins'][6]=z['R']
ret=er.evaluate(d)
old=json.load(open('/tmp/tirg-certificate-20261226/euclid_combined_residual.json'))
ret['scope']='reprice original third score R0 using exact rank-six signed norms, same physical density radius; other ranks unchanged; new full independent coefficient audit pending'
ret['old_rms']=old['rms'];ret['old_rank6']=old['energy'][6];ret['e_upper']=er.fmt(F(ret['rms'])/2)
(here/'reprice_rank6.json').write_text(json.dumps(ret,indent=2)+'\n')
print(json.dumps(ret,indent=2),flush=True)
