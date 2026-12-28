from pathlib import Path
import json,numpy as np
P=Path(__file__).parent
j=json.loads((P.parent/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json').read_text());ks=sorted(set(9*(i*i+j*j+k*k)for i in range(-5,6)for j in range(-5,6)for k in range(-5,6)if 0<i*i+j*j+k*k<=25));assert len(ks)==22
g=float(.02*(5/3)**-.5)
for q in j['roots']:
 if q['config']=='energy' and q['reg']==.0001:
  a=q['control_coeff'];assert len(a)==2*len(ks)
  with (P/f'A_MIX_ROOT{q["held"]}.txt').open('w')as f:
   f.write(format(g,'.55g')+'\n')
   for k,c,d in zip(ks,a[:22],a[22:]):f.write(f'{k} {format(c,".55g")} {format(d,".55g")}\n')
