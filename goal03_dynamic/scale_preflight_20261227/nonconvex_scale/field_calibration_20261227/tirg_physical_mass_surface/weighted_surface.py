from collections import Counter
from fractions import Fraction as F
from itertools import product
import math,json
from pathlib import Path
rows=[]
for R in [12,16,24,32]:
 B={k:sum(x*x for x in k) for k in product(range(-R,R+1),repeat=3) if sum(x*x for x in k)<=R*R}
 T=[k for k,q in B.items() if 3*q>=2*R*R]
 counts={}
 for a in [(1,1,0),(1,2,0)]:
  C=Counter()
  for t in T:
   d=tuple(x-y for x,y in zip(t,a))
   if d in B:C[B[d]]+=1
  counts[a]=C
 b,c=(1,1,0),(1,2,0)
 nb,nc=sum(counts[b].values()),sum(counts[c].values())
 for s in [F(-3),F(-1),F(0),F(1)]:
  r=s*R*R
  W={}
  for a in [b,c]:
   assert min(9*k+r for k in counts[a])>0
   W[a]=sum(F(n)/(9*k+r) for k,n in counts[a].items())
  Cb=-nb+(2*r-4*(18+r))*W[b]
  Cc=-nc+(2*r-4*(45+r))*W[c]
  pred=-math.pi*(math.sqrt(5)-math.sqrt(2))*(9+3*float(s))/(9+float(s))
  row={'R':R,'r_over_R2':str(s),'n_b':nb,'n_c':nc,'W_b_minus_W_c':float(W[b]-W[c]),'weighted_partial_difference_over_R2':float((Cb-Cc)/(R*R)),'asymptotic_prediction':pred,'exact_difference':str(Cb-Cc)}
  rows.append(row);print({k:v for k,v in row.items() if k!='exact_difference'},flush=True)
(Path(__file__).parent/'WEIGHTED_SURFACE.json').write_text(json.dumps(rows,indent=2)+'\n')
