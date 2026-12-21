"""Verify the b-independent prices without reading any tilted control vector."""
from pathlib import Path
from fractions import Fraction as F
import json,sys,subprocess
here=Path(__file__).resolve().parent
assert __debug__
def data(key):
    return json.loads((here.parent/(key+'.json')).read_bytes())
for script,name in [('prepare','prepared'),('bound','upper')]:
    actual=json.loads(subprocess.check_output([sys.executable,'-B',str(here/(script+'.py'))]))
    assert actual==data('tilted_dual/'+name)
    print(name,'ok',flush=True)
new=list(map(F,actual))
old=[F(v['drift']) for v in data('tilted/prices')['pairs']]
V=data('late/combined')['full']['variation']
assert len(new)==len(old)==len(V)==344 and all(0<=x<=y for x,y in zip(new,old))
print('improved rows',sum(x<y for x,y in zip(new,old)))
for rows in (old,new):
    cost=sum(v*F(V[str(i)]) for i,v in enumerate(rows))
    print('fixed late variation, in 1e-6',float(cost*10**6))
