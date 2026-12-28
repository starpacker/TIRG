from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]/'fn_field_active_bc_calibration_price/active_bc_score_price.py';ns={'__file__':str(p)};exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),ns);globals().update({k:v for k,v in ns.items()if not k.startswith('__')})
out={}
for tag,ki,ko in [('b_to_c',18,45),('c_to_b',45,18)]:
 E={k for k,v in K.items()if v==ki};C={k for k,v in K.items()if v==ko};rep=min(C);P=defaultdict(F)
 for a in E:
  c=sub(rep,a)
  if c in K:
   assert c!=O and sub(rep,c)==a
   P[wr((a,c))]+=2*g*(ki-ko)*(F(1,2)if c in E else F(1))
 P={k:v for k,v in P.items()if v};Q=mul(P,conj(P));assert Q==conj(Q)
 lo,hi,center=g4price(Q);mu,var=meanvar(Q);hi=min(hi,mu+sigma*rt(var));lo=max(F(0),lo,mu-sigma*rt(var));nt=len(C)
 out[tag]={'input_K':ki,'output_K':ko,'input_dim':len(E),'output_dim':nt,'representative_k':list(rep),'row_terms':len(P),'row_gamma_norm2':fl(mu),'row_actual_norm2_interval':[fl(lo,False),fl(hi)],'total_actual_norm2_upper':fl(nt*hi),'total_actual_norm_upper':fl(rt(nt*hi)),'mean_conditional_variance_upper':fl(nt*hi),'exact_upper':str(nt*hi),'exact_lower_raw_product_not_variance':str(nt*lo),'exact_row_mu':str(mu)}
 print(tag,out[tag],flush=True)
loc=Path(p).parents[1]/'fn_field_intershell_beta';(loc/'R3_INTERSHELL_BETA_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
