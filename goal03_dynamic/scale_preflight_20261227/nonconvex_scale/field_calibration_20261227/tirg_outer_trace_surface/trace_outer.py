from itertools import product
from fractions import Fraction as F
import json,math
from pathlib import Path
rows=[]
for R in [3,4,5,6,8,12,16,24,32,48]:
 B={k for k in product(range(-R,R+1),repeat=3) if sum(x*x for x in k)<=R*R}
 bs=[]
 for a in [(1,1,0),(1,2,0)]:
  n=sum(tuple(x-y for x,y in zip(a,p)) in B for p in B)
  bs.append(len(B)-n)
 nB=len(B)
 rows.append({'R':R,'N_B':nB,'loss_b':bs[0],'loss_c':bs[1],'delta_n_c_minus_b':bs[0]-bs[1],'b_per_R2':str(F(bs[0],R*R)),'c_per_R2':str(F(bs[1],R*R)),'delta_per_R2':str(F(bs[0]-bs[1],R*R))})
 print(rows[-1],flush=True)
(Path(__file__).parent/'OUTER_TRACE_COUNTS.json').write_text(json.dumps({'rows':rows,'limit_formula':'-pi*(sqrt(5)-sqrt(2))','limit_display':-math.pi*(math.sqrt(5)-math.sqrt(2))},indent=2)+'\n')
