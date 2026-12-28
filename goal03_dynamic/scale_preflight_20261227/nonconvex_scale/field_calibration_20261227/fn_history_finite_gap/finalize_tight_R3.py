"""Actual passive semigroup weak triad signed remainder, no trajectories."""
from pathlib import Path
import sys,json,math
from fractions import Fraction as F
from collections import Counter,defaultdict
from mpmath import iv
P=Path(__file__).resolve().parent;BASE=P.parent
sys.path.insert(0,str(BASE));sys.path.insert(0,str(BASE/'fn_field_R5_primal'))
from passive_conditional_high_dual_qmc import FieldStrang,PARAM,H
from hodge_fourth import graphs,toy
iv.dps=60;I=iv.mpf
def ii(x):return I(x.numerator)/x.denominator
def up(x):return math.nextafter(float(x.b),math.inf)
def lo(x):return math.nextafter(float(x.a),-math.inf)
R=int(sys.argv[1])if len(sys.argv)>1 else 5
M=FieldStrang(R,PARAM[R][0],0,H).model;N=M.N;W=[tuple(map(int,q))for q in M.keys];ix={q:i for i,q in enumerate(W)}
K=[int(x)for x in M.K];m,r,u,g=map(lambda x:F(float(x)),(M.m[0],M.rs[0],M.u,M.g));s=[1/(F(k)+m)for k in K]
Y=I('.268239738012' if R==5 else ('.131' if R==4 else '.112'))
D={2:I('1.205727436382'),4:I('1.532160859907'),6:I('1.995267486160'),8:I('2.778613830253')} if R==5 else {2:I('1.121298128348'),4:I('1.236079836293'),6:I('1.360447313049')}
if R==3:D={int(k):I(v)for k,v in json.load(open(BASE/'fn_history_R3_proof/DENSITY.json'),parse_float=str)['D'].items()}
C=json.load(open(P/f'TRIAD_C_R{R}.json'),parse_float=str);b=json.load(open(P/f'TRIAD_Z_R{R}.json'),parse_float=str)
def vector_bound(j):
 Z={q['degree']:[I(x)for x in q['source_cut_block_square_sum']]for q in j['chaos']}
 L2=iv.sqrt(sum(I(q['variance_upper'])for q in j['chaos']));m4,n=graphs(Z);L4=iv.sqrt(iv.sqrt(m4))
 b={p:up(iv.sqrt(d)*iv.exp((1-I(2)/p)*iv.ln(L2)+I(2)/p*iv.ln(L4)))for p,d in D.items()}
 return min(b.values()),[up(L2),up(L4)],b
Z,z0,zall=vector_bound(b)
static=I(C['C_new'][1])+Y*I(Z);assert static.b<0
# Vsol high quadratic current, use exact integer shell counts.
def count(pidx):
 c=Counter()
 for p in pidx:
  if p==M.i0:continue
  for q in range(N):
   l=ix.get(tuple(a-b for a,b in zip(W[p],W[q])))
   if l is not None and l!=M.i0 and q!=M.i0:c[(K[p],K[q],K[l])]+=1
 return c
def gauss(c):
 v=F(0)
 for (p,q,l),n in c.items():
  cp=F(q+l-p,2);cq=F(p+l-q,2);cl=F(p+q-l,2)
  z=g*(cp-((p+m)*cp+(q+m)*cq+(l+m)*cl)/(p+q+l+3*m))
  v+=2*n*z*z/((q+m)*(l+m))
 return v
def hc2(v):return min(up(iv.sqrt(d*ii(v))*(I(2*p)/I(p-1)-1))for p,d in D.items())
v=gauss(count(range(N)))+2*g*g*sum(k*k*x*x for k,x in zip(K,s));J=I(hc2(v))
# exact full/current component charge-block tightening
current={q['name']:q for q in json.load(open(P/f'CURRENT_BLOCK_R{R}.json'),parse_float=str)}
J=min(J.b,I(vector_bound(current['total'])[0]).b)
jj=[]
for a in [int(C[k])for k in ('a','b','c')]:
 vv=gauss(count([a]));n=K.count(K[a]);jj.append(min(I(hc2(vv)).b,(I(vector_bound(current[str(K[a])])[0])/iv.sqrt(I(2))).b)+Y/iv.sqrt(I(n)))
# Moments are represented as norm of complex scalar and conjugate; divide by sqrt2.
def moments(j):
 Z0={q['degree']:[I(x)for x in q['source_cut_block_square_sum']]for q in j['chaos']}
 V={q['degree']:I(q['variance_upper'])/2 for q in j['chaos']}
 Vgrad={q['degree']:I(q['gradient_variance_upper'])/2 for q in j['chaos']}
 n2={};n4={};grad4={}
 for p,d in D.items():
  t2=I(2*p)/I(p-1)-1;t4=I(4*p)/I(p-1)-1
  n2[p]=up(iv.sqrt(d*sum(t2**k*v for k,v in V.items())))
  # use stronger Gaussian charge-block L2/L4 interpolation
  q4base,_=graphs(Z0);L4base=iv.sqrt(iv.sqrt(q4base/4));L2base=iv.sqrt(sum(V.values()))
  n2[p]=min(n2[p],up(iv.sqrt(d)*iv.exp((1-I(2)/p)*iv.ln(L2base)+I(2)/p*iv.ln(L4base))))
  # Gaussian hypercontractivity 4->4p/(p-1); scale degree blocks before 4th graph.
  Z={k:[w*(t4/3)**(2*k)for w in v]for k,v in Z0.items()}
  q4,_=graphs(Z);n4[p]=up(iv.exp(iv.ln(d*q4/4)/4))
  grad4[p]=up(iv.exp(iv.ln(d)/4)*iv.sqrt(sum(t4**k*v for k,v in Vgrad.items())))
 return dict(L2=min(n2.values()),L4=min(n4.values()),gradient_L4=min(grad4.values()),all_L2=n2,all_L4=n4,all_gradient_L4=grad4)
data=json.load(open(P/f'REMAINDER_GRAD_R{R}.json'),parse_float=str);rows={x['name']:moments(x)for x in data if x['name']!='gradRm'}
Zg={q['degree']:[I(x)for x in q['source_cut_block_square_sum']]for q in next(x for x in data if x['name']=='gradRm')['chaos']}
G4={}
for p,d in D.items():
 t4=I(4*p)/I(p-1)-1;z4={k:[w*(t4/3)**(2*k)for w in v]for k,v in Zg.items()};a4,_=graphs(z4);G4[p]=up(iv.exp(iv.ln(d*a4/4)/4))
rows['Rm']['gradient_L4']=min(G4.values());rows['Rm']['gradient_L4_charge_bounds']=G4
rf,rm=rows['Rf'],rows['Rm'];h=I('.004')
t=[]
for label,diag in (('XaRm','XaRa'),('XbRm','XbRb')):
 t.append(iv.sqrt(I(rows[label]['L2'])**2+2*h*(I(rm['L2'])**2+I(rows[diag]['L2'])*I(rm['L4'])**2)))
CP=jj[2]*I(rf['L2']);CQ=jj[0]*t[1]+jj[1]*t[0];CC=J*I(rf['L4'])*iv.exp(ii(max(F(0),-r))*h)*I(rm['gradient_L4'])
rate=max(F(K[int(C['a'])]+K[int(C['b'])])+2*m,F(K[int(C['c'])])+m)
main=iv.exp(-h*ii(rate))*(-static);fee1=h*(CP+CQ)/2;fee2=h*h*CC/6
lower=2*h*(main-fee1-fee2)
out=dict(R=R,scope='actual passive weak finite-h current; epsilon scales binary frozen g; signed lower candidate, no dynamics/confirmation',h='.004',C_new=C['C_new'],Z_upper=Z,Z_gaussian=z0,Z_all=zall,static_current_upper=up(static),J_total_upper=up(J),J_local_upper=list(map(up,jj)),moment_bounds=rows,T=list(map(up,t)),CP=up(CP),CQ=up(CQ),Ccross=up(CC),main_lower=lo(main),linear_error_upper=up(fee1),mixed_error_upper=up(fee2),signed_weak_difference_lower=lo(lower))
print(json.dumps(out,indent=2))
(P/f'FINITE_TRIAD_TIGHT_R{R}.json').write_text(json.dumps(out,indent=2)+'\n')
