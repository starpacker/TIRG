from pathlib import Path
import json,sys
p=Path(__file__).resolve().parents[1]/'fn_field_active_bc_calibration_price/active_bc_score_price.py';ns={'__file__':str(p)};exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),ns);globals().update({k:v for k,v in ns.items()if not k.startswith('__')})
B=(1,1,0);C=(1,2,0)
def source(k):
 U,D=quad_and_D(k);return real(mul({(neg(k),):F(1)},D))
P=comb((2*q[B]/(q[B]+q[C]),mul({wr((B,neg(B))):F(1)},source(C))),(-2*q[C]/(q[B]+q[C]),mul({wr((C,neg(C))):F(1)},source(B))))
assert not P.get((),0)
# Actual orbit average: keep expanded coefficients for multiplication by zero mode and U0.
pp=proj(P);PS={}
for z,c in pp.items():
 zs={wr(m[k]for k in z)for m in maps}
 for s0 in zs:PS[s0]=c/len(zs)
QY=mul(PS,{(O,):F(1)});Qlo,Qhi,Qcen=g4price(PS);Ylo,Yhi,Ycen=g4price({(O,):F(1)});a,b,c=g4price(QY)
prds=[x*y for x in (Qlo,Qhi)for y in (Ylo,Yhi)];covlo=a-max(prds);covhi=b-min(prds)
print('Q',fl(Qlo,False),fl(Qhi),'Y0',fl(Ylo,False),fl(Yhi),'QY',fl(a,False),fl(b),'Cov',fl(covlo,False),fl(covhi),flush=True)
# Original U0 from exact Hodge primitive. No center.json row for zero shell, use already-paid global P,A*.
U0,D0=quad_and_D(O);U0sq=mul(U0,U0);u0lo,u0hi,_=g4price(U0sq);t0=F('.146926121506066584017')+F('.015918660718898639245');v0=rt(u0hi)+t0
# Gaussian OU inverse source. signs Lgamma ψ=Q.
psi={z:-v/sum(q[k]for k in z)for z,v in PS.items()if z};pNorm=F(0);gNorm=F(0)
for z,v in psi.items():pNorm+=v*v*weight(z)*3**len(z);gNorm+=v*v*weight(z)*sum(q[k]for k in z)*7**(len(z)-1)
fac2=rt(rt(1+sigma*sigma));fac4=rt(fac2);psi2=fac2*rt(pNorm);grad4=fac4*rt(gNorm)
# exact signed U0×ψ, projected product. Expansion size ~3e5; can fallback HC if too large.
ul,uh=-rt(u0hi)*psi2,rt(u0hi)*psi2;vpfee=t0*psi2
# D fourth vector norm: exact orbit representatives, no full graph. D0 correct e0 comparison constant.
e0=F('.02')*sum(F(k)/q[a]for a,k in K.items())-m*(1+trace/2)-m**3/6
count=Counter(tuple(sorted(map(abs,k)))for k in K);d4vec2=F(0)
for k,n in count.items():
 _,D=quad_and_D(k)
 if k==O:D=comb((F(1),D),(F(1),{():e0}))
 d4vec2+=n*sum(v*v*weight(z)*7**len(z)for z,v in D.items())
D4=fac4*rt(d4vec2);res=D4*grad4
fee=v0*res;lo=covlo+ul-vpfee-fee;hi=covhi+uh+vpfee+fee
# direct w bound using existing Q HC from prior result
Q2=F(json.load(open(ROOT/'fn_field_bc_field_ode/FIELD_ODE_PRICE.json'))['M_H']['exact']);directfee=v0*Q2;dlo=covlo-directfee;dhi=covhi+directfee
out={'Q_interval':[fl(Qlo,False),fl(Qhi)],'Y0_interval':[fl(Ylo,False),fl(Yhi)],'QY_interval':[fl(a,False),fl(b)],'Cov_interval':[fl(covlo,False),fl(covhi)],'U0_norm':fl(rt(u0hi)),'T0_norm':fl(t0),'v0_norm':fl(v0),'direct_w_fee':fl(directfee),'direct_M_H_interval':[fl(dlo,False),fl(dhi)],'psi_norm2':fl(psi2),'grad_psi4':fl(grad4),'Upsi_interval':[fl(ul,False),fl(uh)],'Tpsi_fee':fl(vpfee),'D4_vector':fl(D4),'res_norm':fl(res),'res_fee':fl(fee),'OU_M_H_interval':[fl(lo,False),fl(hi)],'min_abs_upper':fl(min(max(abs(dlo),abs(dhi)),max(abs(lo),abs(hi)),Q2)),'exact':{'cov_lo':str(covlo),'cov_hi':str(covhi),'direct_lo':str(dlo),'direct_hi':str(dhi),'OU_lo':str(lo),'OU_hi':str(hi),'v0':str(v0),'psi2':str(psi2),'grad4':str(grad4),'D4':str(D4)}}
oldode=json.load(open(ROOT/'fn_field_bc_field_ode/FIELD_ODE_PRICE.json'));dy=json.load(open(ROOT/'fn_history_bc_propagation/BC_RECOVERED_TRANSPORT_FEE.json'));h=F('.004');Khi=F(dy['K_upper']['exact']);Hhi=F(dy['H_upper']['exact']);Mbound=min(max(abs(dlo),abs(dhi)),max(abs(lo),abs(hi)),Q2);fbound=2*Khi*Mbound+Hhi*(F(oldode['fee']['S_H0'])+h*F(oldode['fee']['S_H1']));out['updated_ODE']={'raw_upper':fl(fbound),'exact_raw':str(fbound),'static_part':fl(2*Khi*Mbound),'normalized_upper':fl(fbound/F(json.load(open(p.parent/'ACTIVE_BC_SCORE_PRICE.json'))['rows'][0]['P_interval'][0])/F(json.load(open(p.parent/'ACTIVE_BC_SCORE_PRICE.json'))['rows'][1]['P_interval'][0]))}
print({k:v for k,v in out.items()if k!='exact'},flush=True)
loc=Path(p).parents[1]/'fn_field_bc_field_static_score';(loc/'STATIC_SCORE_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
