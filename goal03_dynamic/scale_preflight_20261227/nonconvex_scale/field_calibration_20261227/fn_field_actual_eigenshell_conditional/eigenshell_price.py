from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]/'fn_field_active_bc_calibration_price/active_bc_score_price.py';ns={'__file__':str(p)};exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),ns);globals().update({k:v for k,v in ns.items()if not k.startswith('__')})
out={}
for tag,k,n in [('a',(1,0,0),6),('b',(1,1,0),12),('c',(1,2,0),24)]:
 U,D=quad_and_D(k);U2=mul(U,conj(U));assert U2==conj(U2);lo,hi,center=g4price(U2);mu,var=meanvar(U2);hi=min(hi,mu+sigma*rt(var));u=rt(hi)
 t=rt(F(cen[str(K[k])]['mu2']))+F('.015918660718898639245')/rt(F(n),False);v=u+t;fish=n*v*v
 eta=1+F('.1792')*K[k];out[tag]={'eta_shell_r1_bernstein38':str(eta),'mean_conditional_KL_upper_eta':fl(fish/(2*eta)),'exact_KL_upper_eta':str(fish/(2*eta)),'k':list(k),'K':K[k],'shell_real_dimension':n,'U_L2_upper':fl(u),'T_L2_upper':fl(t),'v_L2_upper':fl(v),'mean_conditional_Fisher_upper':fl(fish),'mean_conditional_KL_upper_r1':fl(fish/2),'exact_fisher_upper':str(fish),'exact_KL_upper':str(fish/2),'actual_U2_price':str(hi)}
 print(tag,out[tag],flush=True)
loc=Path(p).parents[1]/'fn_field_actual_eigenshell_conditional';(loc/'R3_EIGENSHELL_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
