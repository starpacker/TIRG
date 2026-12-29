"""Independent checks of contracted D-word and mixed Wick derivative identities."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import json
p=Path(__file__).resolve().with_name('second_tensor_resid.py')
e={'__file__':str(p)}
exec(p.read_text().split('start=time.monotonic()')[0],e)
D=e['Dword'];contract=e['Dword_der'];DF=e['DF'];DG=e['DG'];neg=e['neg'];Fa=e['Fa'];G=e['G']
checks=0
for words,targets in [(list(DF),[neg(G[0])]),(list(DG),list(set(map(neg,Fa))))]:
 # deterministic full-range representatives, including repeated/various ranks
 idx=sorted(set([0,len(words)//7,len(words)//3,len(words)//2,len(words)-1]))
 for ix in idx:
  w=words[ix];full=D(w)
  for k in targets:
   out=defaultdict(F)
   for z,v in full.items():
    n=z.count(k)
    if n:
     zz=list(z);zz.remove(k);out[tuple(zz)]+=n*v
   a={r:v for r,v in out.items()if v}
   assert a==contract(w,k)
   checks+=1
# Mixed second divided difference is symmetric under swapping endpoints antisymmetry,
# within exact interval overlap, including repeated rate variations.
for x,z,y,w in [(F('52.5'),F('52.5'),F('47.5'),F('47.5')),
                (F('52.5'),F('97.5'),F('47.5'),F('92.5')),
                (F('52.5'),F('52.5'),F('47.5'),F('83.5'))]:
 a=e['ddxy'](x,z,y,w);b=e['ddxy'](y,w,x,z);assert a[0]+b[0]<=0<=a[1]+b[1]
 checks+=1
print(json.dumps({'checks':checks,'contract_before_D_exact':True,'mixed_antisymmetry_interval_guard':True,'physical_runs':0},indent=2))
