from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]/'fn_field_active_bc_calibration_price/active_bc_score_price.py';ns={'__file__':str(p)};exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),ns);globals().update({k:v for k,v in ns.items()if not k.startswith('__')})
B=(1,1,0);C=(1,2,0);a=(1,0,0);e=(0,1,0)
def source(k):return real(mul({(neg(k),):F(1)},quad_and_D(k)[1]))
Q=comb((2*q[B]/(q[B]+q[C]),mul({wr((B,neg(B))):F(1)},source(C))),(-2*q[C]/(q[B]+q[C]),mul({wr((C,neg(C))):F(1)},source(B))));Q=proj(Q)
e0=F('.02')*sum(F(k)/q[a]for a,k in K.items())-m*(1+trace/2)-m**3/6
@lru_cache(None)
def D(k):
 z=quad_and_D(k)[1];return comb((F(1),z),(F(1),{():e0})) if k==O else z
@lru_cache(None)
def Lword(z):
 out={z:-sum(q[k]for k in z)}
 for k,n in Counter(z).items():
  rem=list(z);rem.remove(k);out=comb((F(1),out),(F(n),mul(D(k),{tuple(rem):F(1)})))
 return proj(out)
fb=wr((B,neg(B)));fc=wr((C,neg(C)))
words=[fb,fc,wr((a,neg(a))),(O,),(O,O),wr((a,e,neg(B))),wr((B,e,neg(C))),wr(fb+fc),wr(fb+fb),wr(fc+fc),wr((O,)+fb),wr((O,)+fc),wr((a,C,neg(B),neg(B)))]
cc=ROOT/'fn_history_original_typical/bc_actual_small_source/SELECTED_STATIONARY_CONTROLS.json';ctrl=json.load(open(cc));coeff=list(map(F,ctrl['coefficients']))
R=comb((F(1),Q),*((k,Lword(x))for k,x in zip(coeff,words)))
assert R.get((),F())==0
norm=lambda P:sum(v*v*weight(z)/orbit(z)for z,v in P.items()if z)
assert norm(R)==F(ctrl['variance'])
# orbit canonical derivative zero-mode commutes; coefficients of orbit-summed basis unchanged except multiplicity.
Dpsi=defaultdict(F)
for c,z in zip(coeff,words):
 if O in z:
  rem=list(z);rem.remove(O);Dpsi[canon(tuple(rem))]+=c*z.count(O)
Dpsi={k:v for k,v in Dpsi.items()if v}
# orbit average Q multiplied by scalar Y0: Wick raise+lower with exact orbit cardinality changes implicit orbit SUM convention
RY=defaultdict(F)
for z,v in R.items():
 RY[canon(wr(z+(O,)))]+=v
 if O in z:
  rem=list(z);rem.remove(O);RY[canon(tuple(rem))]+=v*z.count(O)*s[O]
RY={k:v for k,v in RY.items()if v}
# actual g4 price for canonical orbit sums, no expanding
@lru_cache(None)
def normw(z):return weight(z)/orbit(z)
def price(P):
 cen=sum(v*G.get(z,F())*prod(s[k]for k in z)for z,v in P.items());var=sum(v*v*normw(z)for z,v in P.items()if z);fee=eps*rt(var);return cen-fee,cen+fee,cen
rank=defaultdict(F)
for z,v in R.items():rank[len(z)]+=v*v*normw(z)
fac=rt(rt(1+sigma*sigma));norm2=fac*rt(sum(3**d*v for d,v in rank.items()))
Rlo,Rhi,Rcen=price(R);Ylo,Yhi,Ycen=price({(O,):F(1)});dlo,dhi,dc=price(Dpsi)
# signed combined direct covariance part + derivative explicit
combined=comb((F(1),RY),(F(1),Dpsi));clo,chi,ccen=price(combined);prds=[x*y for x in (Rlo,Rhi)for y in (Ylo,Yhi)];covlo=clo-max(prds);covhi=chi-min(prds)
v0=F(json.load(open(ROOT/'fn_field_bc_field_static_score/STATIC_SCORE_PRICE.json'))['exact']['v0']);wfee=v0*norm2
lo,hi=covlo-wfee,covhi+wfee
slo,shi=dlo-norm2,dhi+norm2
prior=json.load(open(ROOT/'fn_field_bc_field_static_score/STATIC_SCORE_PRICE.json'));Mprev=max(abs(F(prior['exact']['direct_lo'])),abs(F(prior['exact']['direct_hi'])))
M=min(max(abs(lo),abs(hi)),max(abs(slo),abs(shi)),Mprev)
dy=json.load(open(ROOT/'fn_history_bc_propagation/BC_RECOVERED_TRANSPORT_FEE.json'));oldode=json.load(open(ROOT/'fn_field_bc_field_ode/FIELD_ODE_PRICE.json'));h=F('.004');Khi=F(dy['K_upper']['exact']);Hhi=F(dy['H_upper']['exact']);Fhi=2*Khi*M+Hhi*(F(oldode['fee']['S_H0'])+h*F(oldode['fee']['S_H1']))
out={'word_count':len(R),'old_variance_exact':str(norm(R)),'rank_sq':{str(k):str(v)for k,v in rank.items()},'actual_R2':fl(norm2),'Dpsi_interval':[fl(dlo,False),fl(dhi)],'R_interval':[fl(Rlo,False),fl(Rhi)],'combined_cov_derivative_interval':[fl(covlo,False),fl(covhi)],'w_fee':fl(wfee),'M_H_direct_score_interval':[fl(slo,False),fl(shi)],'M_H_decomp_interval':[fl(lo,False),fl(hi)],'M_H_min_abs':fl(M),'ODE_raw_upper':fl(Fhi),'exact':{'lo':str(lo),'hi':str(hi),'Dpsi_lo':str(dlo),'Dpsi_hi':str(dhi),'actual_R2':str(norm2),'M':str(M),'Fhi':str(Fhi)}}
# Deterministic same 13-dimensional control span, HC-weighted norm proposal only.
# Exact post-verification of rounded coefficients; no optimizing physical response sign.
import numpy as np
L=[Lword(z) for z in words]
def hcross(P,Q):
 if len(P)>len(Q):return hcross(Q,P)
 return sum(v*Q.get(z,F())*normw(z)*3**len(z)for z,v in P.items()if z)
# Only four controls with obvious zero-mode derivative or direct b,c powers; bounded small subset,
# plus the two neutral triad controls which have no explicit field derivative.
inds=[0,1,3,4,5,6,10,11]
mat=[[hcross(L[i],L[j])for j in inds]for i in inds];rhs=[hcross(Q,L[i])for i in inds]
sol=np.linalg.lstsq(np.array([[float(v)for v in rr]for rr in mat]),-np.array([float(v)for v in rhs]),rcond=1e-12)[0]
newcoeff=[F(0)]*len(words)
for i,x in zip(inds,sol):newcoeff[i]=F(round(float(x)*10**10),10**10)
Rnew=comb((F(1),Q),*((k,Lword(z))for k,z in zip(newcoeff,words)if k));Rnew.pop((),None) # harmless constant: covariance and centered scores unaffected
Dpnew=defaultdict(F)
for c,z in zip(newcoeff,words):
 if O in z:
  rem=list(z);rem.remove(O);Dpnew[canon(tuple(rem))]+=c*z.count(O)
Dpnew={k:v for k,v in Dpnew.items()if v};RYnew=defaultdict(F)
for z,v in Rnew.items():
 RYnew[canon(wr(z+(O,)))]+=v
 if O in z:
  rem=list(z);rem.remove(O);RYnew[canon(tuple(rem))]+=v*z.count(O)*s[O]
combnew=comb((F(1),RYnew),(F(1),Dpnew));rlo,rhi,_=price(Rnew);cl,ch,_=price(combnew);prd=[x*y for x in (rlo,rhi)for y in (Ylo,Yhi)];cl-=max(prd);ch-=min(prd)
newnorm=fac*rt(hcross(Rnew,Rnew));nfee=v0*newnorm;nm=max(abs(cl-nfee),abs(ch+nfee));NF=2*Khi*nm+Hhi*(F(oldode['fee']['S_H0'])+h*F(oldode['fee']['S_H1']))
out['optional_HC_subset']={'inds':inds,'coefficients':[str(x)for x in newcoeff],'norm2':fl(newnorm),'combined_cov_D_interval':[fl(cl,False),fl(ch)],'M_H_abs':fl(nm),'ODE_raw_upper':fl(NF),'exact_M':str(nm),'exact_F':str(NF)}
print({k:v for k,v in out.items()if k not in ['exact','rank_sq','old_variance_exact']},flush=True)
loc=Path(p).parents[1]/'fn_field_bc_derivative_controls';(loc/'DERIVATIVE_CONTROL_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
