from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]/'fn_field_active_bc_calibration_price/active_bc_score_price.py';ns={'__file__':str(p)};exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),ns);globals().update({k:v for k,v in ns.items()if not k.startswith('__')})
old=json.load(open(p.parent/'ACTIVE_BC_SCORE_PRICE.json'));dyn=json.load(open(ROOT/'fn_history_bc_propagation/BC_RECOVERED_TRANSPORT_FEE.json'));B=(1,1,0);C=(1,2,0)
N=10**15
def rootn(x,n):
 x=F(x);v=(x*N**n).numerator//(x*N**n).denominator;lo=0;hi=1
 while hi**n<=v:hi*=2
 while hi-lo>1:
  m=(lo+hi)//2
  if m**n<=v:lo=m
  else:hi=m
 a=F(lo,N);return a if a**n==x else a+F(1,N)
def fac(p):return rootn(1+sigma*sigma,2*p)
def HC(rank,p):return fac(p)*rt(sum(c*(2*p-1)**d for d,c in rank.items()))
def ranks(P,center=True,grad=False):
 out=defaultdict(F)
 for z,c in P.items():
  if not z and (grad or center):continue
  if grad:out[len(z)-1]+=c*c*weight(z)*sum(q[t]for t in z)
  else:out[len(z)]+=c*c*weight(z)
 if center and not grad:
  # actual mean minus Gaussian center <=sigma * centered gamma norm
  out[0]=sigma*sigma*sum(out.values())
 return out
R={};out={};dpoly={}
for idx,(name,k)in enumerate([('b',B),('c',C)]):
 U,D=quad_and_D(k);D0=comb((F(1),D),(F(-2),U));Rpol=comb((F(2),real(mul({(neg(k),):F(1)},D))));R0pol=comb((F(2),real(mul({(neg(k),):F(1)},D0))));dpoly[name]=Rpol
 rank=ranks(Rpol);rank0=ranks(R0pol);gr=ranks(Rpol,grad=True)
 rr={'R2':min(HC(rank,2),F(dyn['rows'][idx]['R2']['exact'])),'R4':min(HC(rank,4),F(dyn['rows'][idx]['R4']['exact'])),'R6':HC(rank,6),'R02':min(HC(rank0,2),F(dyn['rows'][idx]['R02']['exact'])),'R04':HC(rank0,4),'G2':HC(gr,2),'G4':HC(gr,4),'T2':F(old['rows'][idx]['exact']['T_bound']),'X2':rt(F(old['rows'][idx]['P_interval'][1])),'X4':F(dyn['rows'][idx]['X4']['exact'])}
 # exact true X6 via gamma shell orbit: variance single S³ <= (6!-3!²), average independent n unoriented modes.
 n=6 if idx==0 else 12
 rr['X6']=rootn((F(6)+sigma*rt(F(720-36,n)))*s[k]**3,6);rr['X8']=rootn((F(24)+sigma*rt(F(40320-576,n)))*s[k]**4,8)
 R[name]=rr;out[name]={k:fl(v)for k,v in rr.items()};out[name]['exact']={k:str(v)for k,v in rr.items()};print(name,out[name],flush=True)
# Q_bc fixed source; no old controls. orbit average across cubic spatial group preserves μ_H and its derivative.
Q=comb((q[B]/(q[B]+q[C]),mul({wr((B,neg(B))):F(1)},dpoly['c'])),(-q[C]/(q[B]+q[C]),mul({wr((C,neg(C))):F(1)},dpoly['b'])))
assert not Q.get((),0);Qp=proj(Q);rank=defaultdict(F)
for z,c in Qp.items():rank[len(z)]+=c*c*weight(z)/orbit(z)
M=HC(rank,2);out['M_H']={'upper':fl(M),'exact':str(M),'orbit_words':len(Qp),'rank_sq':{str(k):str(v)for k,v in rank.items()}}
# μ[s_H R_b^- P R_c] and reverse derivative and dynamic derivative.
s6=rootn(50,6);s4=rootn(5,4);s8=rootn(850,8);s2=F(1);sqrt2=rt(F(2));S0=F(0);S1=F(0)
for i,j in [('b','c'),('c','b')]:
 a,b=R[i],R[j]
 # reverse residual equals centered R0 minus 4 centered Re Xbar T. Both center derivatives vanish in pair.
 density=min(a['R04']*b['R4'],s4*a['R02']*b['R4'],s4*a['R04']*b['R2'])+4*a['T2']*(min(s6*a['X6']*b['R6'],s8*a['X8']*b['R4'])+a['X2']*b['R2'])
 rev=2*sqrt2*a['X4']*b['R4']
 prop=a['R02']*b['G2']+4*a['T2']*(a['X4']*b['G4']+a['X2']*b['G2'])
 S0+=density+rev;S1+=prop
 out[i+'_to_'+j]={k:fl(v)for k,v in [('density',density),('reverse_score_grad',rev),('prop_times_t',prop)]}
Khi=F(dyn['K_upper']['exact']);Hhi=F(dyn['H_upper']['exact']);h=F('.004');Fhi=2*M*Khi+Hhi*S0+Hhi*h*S1
out['fee']={'S_H0':fl(S0),'S_H1':fl(S1),'S_H_at_h':fl(S0+h*S1),'raw_upper':fl(Fhi),'exact_raw':str(Fhi),'static_part':fl(2*M*Khi),'source_part':fl(Hhi*S0),'prop_part':fl(Hhi*h*S1),'normalized_upper':fl(Fhi/F(old['rows'][0]['P_interval'][0])/F(old['rows'][1]['P_interval'][0]))}
print('M',out['M_H']['upper'],'fee',out['fee'],flush=True)
loc=Path(p).parents[1]/'fn_field_bc_field_ode';(loc/'FIELD_ODE_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
