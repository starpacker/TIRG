from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
p=root/'fn_field_active_bc_calibration_price/active_bc_score_price.py'
ns={'__file__':str(p)};exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),ns);globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
B=(1,1,0);C=(1,2,0)
def h(a,k):
 c=sub(k,a)
 return 2*g*(K[a]-K[k])/(q[a]+q[k]+q[c]) if c in K else F()
def flow(a,k,part):
 z={}
 for t in [a,neg(a)]:
  c=sub(k,t)
  if c not in K:continue
  hh=h(t,k)+(g if part=='defect' else 0) if part!='gradient' else -g
  z=comb((F(1),z),(hh,{wr((t,c)):F(1),():s[t] if c==neg(t) else F(0)}))
 return z
out={}
for tag,a in [('b',B),('c',C)]:
 plo=F(pr['P'+tag]['lo']);out[tag]={}
 for threshold in [54,72,81]:
  pp={}
  for part in ['original','gradient','defect']:
   polynomial={}
   for k in K:
    if K[k]<threshold:continue
    v=flow(a,k,part)
    polynomial=comb((F(1),polynomial),(F(1),mul(v,conj(v))))
   mu,var=meanvar(polynomial);lo,hi,center=g4price(polynomial)
   hi=min(hi,mu+sigma*rt(var))
   pp[part]={'words':len(polynomial),'normalized_L2_upper':fl(rt(hi)/plo),'actual_squared_numerator_upper':str(hi)}
  U={}
  for t in [a,neg(a)]:
   for k in K:
    l=sub(t,k)
    if l not in K or max(K[k],K[l])<threshold:continue
    word=wr((neg(t),k,l))
    # Y centered; Wick corrections vanish since at least one high leg,
    # except when the other leg is opposite to the observed input (then remaining 2t may be high).
    cubic={word:F(1)}
    for i in range(3):
     for j in range(i+1,3):
      if word[i]==neg(word[j]):cubic=comb((F(1),cubic),(s[word[i]],{(word[3-i-j],):F(1)}))
    U=comb((F(1),U),(F(1,2)/plo,cubic))
  usq=mul(U,U);mu,var=meanvar(usq);_,hi,_=g4price(usq);hi=min(hi,mu+sigma*rt(var))
  pp['potential']={'words':len(U),'norm_upper_for_raw_U':fl(rt(hi)),'actual_squared_upper_using_P_lower':str(hi)}
  out[tag][str(threshold)]=pp
  print(tag,threshold,{k:v.get('normalized_L2_upper',v.get('norm_upper_for_raw_U')) for k,v in pp.items()})
(Path(__file__).parent/'HIGH_GRADIENT_DEFECT.json').write_text(json.dumps(out,indent=2)+'\n')
