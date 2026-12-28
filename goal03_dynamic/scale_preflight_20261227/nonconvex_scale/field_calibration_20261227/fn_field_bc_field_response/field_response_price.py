"""Proof-only original active R3 field response upper; exact source and old density, no trajectory."""
from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]/'fn_field_active_bc_calibration_price/active_bc_score_price.py';ns={'__file__':str(p)};exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),ns);globals().update({k:v for k,v in ns.items()if not k.startswith('__')})
old=json.load(open(p.parent/'ACTIVE_BC_SCORE_PRICE.json'));out={};vfac=rt(rt(1+sigma*sigma))
for row,k in zip(old['rows'],[(1,1,0),(1,2,0)]):
 name=row['mode'];plo,phi=map(F,row['P_interval']);M2=F(row['M2_interval'][1]);V=(M2-1)*phi**2
 U,D=quad_and_D(k);S={():s[k],wr((k,neg(k))):F(1)}
 Lf=comb((F(2),{():F(1)}),(-2*q[k],S),(F(2),real(mul({(neg(k),):F(1)},D))))
 # vector hypercontractive transfer for true density L², exact gamma norm/gradient by Wick rank
 lp2=sum(c*c*weight(z)*3**len(z)for z,c in Lf.items())
 gd2=sum(c*c*weight(z)*sum(q[t]for t in z)*3**(len(z)-1)for z,c in Lf.items()if z)
 lbase=vfac*rt(lp2);grad=vfac*rt(gd2)
 # sharper Lf from old exact R2 with centered true residual and stationary centering
 olddyn=json.load(open(ROOT/'fn_history_bc_propagation/BC_RECOVERED_TRANSPORT_FEE.json'))['rows'][0 if name=='b'else 1]
 lb=min(lbase,2*q[k]*rt(V)+F(olddyn['R2']['exact']))
 # sharpen grad by triangle splitting comparison linear power derivative exactly true second moment plus residual rank
 Rpoly=comb((F(2),real(mul({(neg(k),):F(1)},D))))
 rg2=sum(c*c*weight(z)*sum(q[t]for t in z)*3**(len(z)-1)for z,c in Rpoly.items()if z)
 gradtri=2*q[k]*rt(2*phi)+vfac*rt(rg2);grad=min(grad,gradtri)
 out[name]={'P_hi':str(phi),'sd_f_upper':str(rt(V)),'grad_f_upper':str(rt(2*phi)),'L_f_upper':str(lb),'grad_L_f_upper':str(grad),'raw_HC_L_upper':fl(lbase),'raw_HC_gradient_upper':fl(vfac*rt(gd2)),'comparison_split_gradient_upper':fl(gradtri),'HC_L2_gamma_exact':str(lp2),'HC_gradient2_gamma_exact':str(gd2),'display':{'sd_f':fl(rt(V)),'grad_f':fl(rt(2*phi)),'L_f':fl(lb),'grad_L_f':fl(grad)}}
 print(name,out[name]['display'])
b=out['b'];c=out['c'];h=F('.004')
fee=h*sum(F(x['grad_f_upper'])*F(y['L_f_upper'])+F(x['sd_f_upper'])*F(y['grad_L_f_upper'])for x,y in [(b,c),(c,b)])
# compare direct end-point Cauchy derivative for stationary synchronous field path
endpoint=2*sum(F(x['grad_f_upper'])*F(y['sd_f_upper'])for x,y in [(b,c),(c,b)])
pb,pc=map(F,(old['rows'][0]['P_interval'][0],old['rows'][1]['P_interval'][0]));
out['fee']={'h_tangent_raw_upper':fl(fee),'endpoint_raw_upper':fl(endpoint),'min_raw_exact':str(min(fee,endpoint)),'min_normalized_upper':fl(min(fee,endpoint)/(pb*pc)),'epsilon_ward_r1u1_raw_upper':fl(2*min(fee,endpoint))}
print(out['fee'])
loc=Path(p).parents[1]/'fn_field_bc_field_response';(loc/'FIELD_RESPONSE_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
