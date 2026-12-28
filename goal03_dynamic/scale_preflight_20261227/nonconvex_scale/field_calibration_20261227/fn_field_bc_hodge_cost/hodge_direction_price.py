from pathlib import Path
import hashlib,json
# reuse exact comparison algebra only, not expensive previous experiment
p=Path(__file__).resolve().parents[1]/'fn_field_active_bc_calibration_price/active_bc_score_price.py'
exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),{'__file__':str(p)}) if False else None
ns={'__file__':str(p)};exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),ns);globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
from collections import defaultdict
B=(1,1,0);C=(1,2,0);L={B,neg(B),C,neg(C)}
def h(a,k):
 c=sub(k,a)
 return F(K[a]-K[k],25)/(q[a]+q[k]+q[c]) if c in K else F()
def flow(a,k):
 z={}
 for t in [a,neg(a)]:
  c=sub(k,t);hh=h(t,k)
  if hh:
   z=comb((F(1),z),(hh,{wr((t,c)):F(1),():s[t] if c==neg(t) else F(0)}))
 return z
out={}
for tag,a in [('b',B),('c',C)]:
 Plo=F(pr['P'+tag]['lo']);P=defaultdict(dict)
 for k in K:
  v=flow(a,k)
  if not v:continue
  z=mul(v,conj(v));key='low' if k in L else 'high';P[key]=comb((F(1),P[key]),(F(1),z))
 P['all']=comb((F(1),P['low']),(F(1),P['high']))
 out[tag]={}
 for key,z in P.items():
  mu,var=meanvar(z);lo,hi,center=g4price(z);hi=min(hi,mu+sigma*rt(var))
  out[tag][key]={'words':len(z),'gamma2':fl(mu),'actual2_upper':fl(hi),'actual2_exact':str(hi),'normalized_L2_upper':fl(rt(hi)/Plo),'gamma_centered_sd':fl(rt(var))}
 print(tag,out[tag],flush=True)
loc=Path(p).parents[1]/'fn_field_bc_hodge_cost';(loc/'HODGE_DIRECTION_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
