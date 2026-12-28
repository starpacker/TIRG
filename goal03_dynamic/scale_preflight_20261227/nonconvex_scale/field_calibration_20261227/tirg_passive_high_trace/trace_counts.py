from itertools import product
from fractions import Fraction as F
import json
from pathlib import Path
def count(R,ratio):
 T={k for k in product(range(-R,R+1),repeat=3) if ratio*R*R<=sum(x*x for x in k)<=R*R}
 def n(a):return sum(tuple(x-y for x,y in zip(a,p)) in T for p in T)
 nb,nc=n((1,1,0)),n((1,2,0))
 return {'N_T':len(T),'n_b':nb,'n_c':nc,'delta_c_minus_b':nc-nb,'ratio':str(ratio)}
out={str(R):[count(R,rat) for rat in [F(2,3),F(8,9),F(1)]] for R in [3,4,5,6,8,12,16,24]}
for k,v in out.items():print(k,v)
(Path(__file__).parent/'TRACE_COUNTS.json').write_text(json.dumps(out,indent=2)+'\n')
