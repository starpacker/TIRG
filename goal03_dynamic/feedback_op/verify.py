"""Rebuild the three prices. Check that the stored costs pay all three pieces."""
import sys,subprocess,json
from fractions import Fraction as F
from pathlib import Path
root=Path(__file__).resolve().parent
assert __debug__
for name in ('quadratic','linear','cost'):
    data=json.loads(subprocess.check_output([sys.executable,'-B','-X','utf8',str(root/(name+'.py'))]))
    assert data==json.loads((root/(name+'.json')).read_bytes())
    print(name,'OK')
for r in data['cost'].values():assert F(r['upper'])>=sum(F(r[k]) for k in ('gaussian','linear','quadratic'))
