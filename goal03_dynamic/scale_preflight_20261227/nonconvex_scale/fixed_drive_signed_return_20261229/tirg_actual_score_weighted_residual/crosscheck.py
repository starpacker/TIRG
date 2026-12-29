from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations
import contextlib,io,json
p=Path(__file__).resolve().parent/'check.py';e={'__file__':str(p)}
exec(p.read_text().split('out={};weighted=')[0],e)
W=e['W'];WS=e['WS'];sub=e['sub'];neg=e['neg'];c=e['c'];s=e['s'];gp=e['gp'];normcoef=e['normcoef']
out={}
for p0 in [(0,0,0),(0,1,1),(1,2,2)]:
 raw=defaultdict(F)
 for k in W:
  l=sub(p0,k)
  if l not in WS:continue
  v=c(k,neg(p0))
  raw[tuple(sorted((k,l)))]+=F(-3,2)*v
  if not v:continue
  for a in W:
   for b in W:
    j=sub(sub(k,a),b)
    if j in WS:raw[tuple(sorted((a,b,j,l)))]+=v/6
 wick=defaultdict(F)
 for r,v in raw.items():
  wick[r]+=v
  for i,j in combinations(range(len(r)),2):
   if r[i]!=neg(r[j]):continue
   rem=[k for k in range(len(r))if k not in (i,j)]
   wick[tuple(r[k]for k in rem)]+=v*s(r[i])
  if len(r)==4:
   for i in (1,2,3):
    u,v0=[k for k in range(1,4)if k!=i]
    if r[0]==neg(r[i]) and r[u]==neg(r[v0]):wick[()]+=v*s(r[0])*s(r[u])
 gn=defaultdict(F)
 for r,v in wick.items():gn[len(r)]+=normcoef(r,v)
 x=gp(p0)
 assert (gn[0],gn[2],gn[4])==x
 out[str(p0)]={'exact_match':True,'raw_roots':len(raw),'gauss_rank_norms':list(map(float,x))}
print(json.dumps(out,indent=2))
