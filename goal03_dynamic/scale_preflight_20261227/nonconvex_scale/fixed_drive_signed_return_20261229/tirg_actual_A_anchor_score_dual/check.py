from pathlib import Path
import json,time
root=Path(__file__).resolve().parent.parent
src=root/'fn_field_A_direct_twoform_anchor/test.py'
e={'__file__':str(src)};exec(src.read_text().split("out={'scope'")[0],e)
globals().update({k:v for k,v in e.items()if not k.startswith('__')})
H=VWT
# Candidate low-dimensional static goal-targeted solve. Full true A applied to every trial.
def led(poly):
 return {'sd':float(sqn(poly))**.5,'mean':float(poly.get((),0)),'rank_count':dict(Counter(map(len,poly)))}
def normmass(w,v):return v*v*norm(w)/orb(w)[1]
print(json.dumps({'scope':'math-only static anchor dual, no actual propagation certificate','H':led(H)}),flush=True)
top=sorted(((normmass(w,v),w,v)for w,v in H.items()if len(w)==5),reverse=True)
top7=sorted(((normmass(w,v),w,v)for w,v in H.items()if len(w)==7),reverse=True)
zlow={w:v/lam(w)for w,v in H.items()if len(w)<=3 and w}
# Trial one includes largest 8 rank5 only, no rank7 trial. Outside rank7 generated fully.
zz=dict(zlow)
zz.update({w:v/lam(w)for _,w,v in top[:8]})
for name,z in [('low',zlow),('top8_rank5',zz)]:
 Az=Au(z);R=plus((H,F(1)),(Az,-F(1)))
 print(json.dumps({'trial':name,'count':len(z),'residual':led(R),'tail_fee_e':float(F('2.256')**2*F('9.665')*sqn(R))**.5}),flush=True)
# known residual vector: actual V−∇sT−δμ M_phys = δμ M_J−δγ M_J + αe0
Z=(0,0,0)
K=lambda k:9*sum(x*x for x in k)
alpha=F(json.load(open(root/'tirg_actual_score_weighted_residual/LEDGER_SHIFT.json'))['shift_exact'])
def c(k,l):
 q=neg(add(k,l))
 return F(2*(K(l)-K(k)))/(a(k)+a(l)+a(q)) if q in WS else F(0)
@lru_cache(None)
def Rk(p):
 out=defaultdict(F)
 if p==Z:out[()]+=alpha
 for k in W:
  l=sub(p,k)
  if l not in WS:continue
  C=c(k,neg(p))
  if not C:continue
  for rr,v in Dk(k):
   for w,f in wigprod((l,),rr):out[w]+=C*v*f
 return tuple((w,v)for w,v in out.items()if v)
def Ract(w):
 out=defaultdict(F)
 for i,p in enumerate(w):
  for x,v in Rk(p):
   for rr,c0 in wigprod(x,w[:i]+w[i+1:]):out[rr]+=v*c0
 return {w:v for w,v in out.items()if v}
# Full polynomial fee for low trial, plus selected top8 if runtime manageable.
for name,z in [('low',zlow)]: 
 q=act_orbit(z,Ract)
 sd=float(sqn(q))**.5
 mean=float(q.get((),0))
 R=plus((H,F(1)),(Au(z),-F(1)))
 fee=(F('2.256')**2*F('9.665')*sqn(R))**.5 if False else float(F('2.256')**2*F('9.665')*sqn(R))**.5
 fee+=float(F('.6181'))**.5*sd
 print(json.dumps({'trial':name,'goal_dual_polynomial':led(q),'true_eH_abs_upper':abs(mean)+fee,'actual_time_scaled_abs_upper':2*.0032749776*(abs(mean)+fee)}),flush=True)
