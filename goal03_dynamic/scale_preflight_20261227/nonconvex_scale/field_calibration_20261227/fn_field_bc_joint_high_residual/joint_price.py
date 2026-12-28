from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]/'fn_field_active_bc_calibration_price/active_bc_score_price.py';ns={'__file__':str(p)};exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),ns);globals().update({k:v for k,v in ns.items()if not k.startswith('__')})
B=(1,1,0);C=(1,2,0)
price=json.load(open(p.parent/'ACTIVE_BC_SCORE_PRICE.json'));T={r['mode']:F(r['exact']['T_bound']) for r in price['rows']}
def h(a,k):
 c=sub(k,a);return F(K[a]-K[k],25)/(q[a]+q[k]+q[c])if c in K else F()
def source(a,th):
 out={}
 for k in K:
  if K[k]<th:continue
  for t in (a,neg(a)):
   c=sub(k,t);hh=h(t,k)
   if not hh:continue
   # div of H gradient = 0 termwise, remaining weighted reference Gaussian divergence.
   z=mul(mul({(neg(k),):F(1)},{(t,):F(1)}),{(c,):F(1)})
   out=comb((F(1),out),(-q[k]*hh,z))
 return out
def price2(z):
 Q=mul(z,z);mu,var=meanvar(Q);lo,hi,c=g4price(Q);return min(hi,mu+sigma*rt(var))
out={}
for tag,a in [('b',B),('c',C)]:
 plo,phi=map(F,(pr['P'+tag]['lo'],pr['P'+tag]['hi']));w=source(a,0)
 # verify whole polynomial = 2Re barX U
 U,_=quad_and_D(a);check=real(mul({(neg(a),):F(1)},U));assert w==comb((F(2),check))
 out[tag]={};
 for th in [0,54,72,81]:
  z=source(a,th);assert z==conj(z)
  mu,var=meanvar(z);upper=price2(z)
  out[tag][str(th)]={'words':len(z),'gamma_norm':fl(rt(var+mu*mu)/plo),'true_norm_upper':fl(rt(upper)/plo),'true_norm2_raw_upper_exact':str(upper)}
 # old T2 + actual X4; f4 comparison |S/P-1| via gamma density exact E|X|^8 and E|f|^8
 # Hölder for X4 via orbit (not required); f4 bound via polynomial expansion as exact worst endpoints convexity in 1/P.
 n=12 if tag=='b' else 24
 X4=rt(rt((2+sigma*rt(F(40,n)))*s[a]**2))
 # use univariate direct E_gamma f^4 and f^8; true sum <= mean+sigma sqrt(var)
 from math import comb as binom
 def fm(N,P):return sum(F(binom(N,j))*(-1)**(N-j)*F(factorial(j))*s[a]**j/P**j for j in range(N+1))
 v4=max(fm(4,plo)+sigma*rt(fm(8,plo)-fm(4,plo)**2),fm(4,phi)+sigma*rt(fm(8,phi)-fm(4,phi)**2))
 # safe use convexity true expectation E f^4 as function of inverse P, upper endpoints suffice
 f4=rt(rt(v4));varf=F(price['rows'][0 if tag=='b'else 1]['M2_interval'][1])-1
 out[tag]['other']={'P_lo':str(plo),'T2':str(T[tag]),'X4':str(X4),'f4':str(f4),'varf_upper':str(varf)}
 print(tag,{k:v for k,v in out[tag].items() if k!='other'},flush=True)
for tag,j in [('b','c'),('c','b')]:
 a=out[tag]['other'];other=out[j]['other'];fee=2*F(a['T2'])*F(a['X4'])*F(other['f4'])/F(a['P_lo']);out[tag]['T_pair_fee']=fl(fee);out[tag]['T_pair_h_fee']=fl(fee*F('.004'))
 print(tag,'pair T',out[tag]['T_pair_fee'],out[tag]['T_pair_h_fee'])
loc=Path(p).parents[1]/'fn_field_bc_joint_high_residual';(loc/'JOINT_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
