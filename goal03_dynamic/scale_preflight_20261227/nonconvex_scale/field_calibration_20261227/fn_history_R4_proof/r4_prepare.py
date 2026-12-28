"""R4 fixed physical parameters; exact Gaussian density and analytic Hodge C.
No acquisitions, no fitting, no R5 output modifications."""
from pathlib import Path
import sys,math,json
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import permutations,product
from decimal import Decimal,localcontext
P=Path(__file__).resolve().parent;BASE=P.parent
sys.path.insert(0,str(BASE));sys.path.insert(0,str(BASE/'fn_field_R5_primal'))
from passive_R5_weak_C_gaussian_hodge import build,wick
from passive_R5_weak_C_sym_native import native_norm
from passive_R5_weak_C_sym_tensor import residual_coeff as orig_residual
from passive_conditional_high_dual_qmc import FieldStrang,PARAM,H,S,setup,CAM
from mpmath import iv
iv.dps=60;I=iv.mpf
def ii(x):return I(x.numerator)/x.denominator
def up(x):return math.nextafter(float(x.b),math.inf)
def lo(x):return math.nextafter(float(x.a),-math.inf)
R=4;M=FieldStrang(R,PARAM[R][0],0,H).model;N=M.N
m,r,u,g=map(lambda x:F(float(x)),[M.m[0],M.rs[0],M.u,M.g])
K=[int(k)for k in M.K];s=[1/(F(k)+m)for k in K];S0=sum(s);ss=[F(float(z))for z in S];W=[tuple(map(int,q))for q in M.keys];ix={q:i for i,q in enumerate(W)};neg=lambda i:N-1-i
# exact centered log-density variance; pair Fourier convolution.
pp=defaultdict(F)
for i,p in enumerate(W):
 for j,q in enumerate(W):pp[tuple(a+b for a,b in zip(p,q))]+=s[i]*s[j]
A=(m-r)/2;c=A-u*S0/4;v=2*c*c*sum(x*x for x in s)+u*u/24*sum(x*x for x in pp.values());mu=A*S0-u/8*S0*S0;G=6*A*A/u;d=G-mu
# Jensen E exp Y >=1. e^{tY} upper quadratic globally for Y<=d.
D={p:iv.exp(iv.ln(1+ii(v)*(iv.exp(p*ii(d))-1-p*ii(d))/ii(d*d))/p)for p in (2,3,4,6,8)}
CV=iv.sqrt(D[2]**2-1)
data=dict(scope='strict actual binary; finite Gaussian exact Wick variance; upper quadratic and Jensen',N=N,r=str(r),m=str(m),u=str(u),g=str(g),variance_upper=up(ii(v)),Y_upper=up(ii(d)),D={p:up(z)for p,z in D.items()},CV_upper=up(CV))
(P/'DENSITY_TAYLOR.json').write_text(json.dumps(data,indent=2)+'\n');print(data,flush=True)
if (P/'DENSITY.json').exists():
 D={int(k):I(v) for k,v in json.load(open(P/'DENSITY.json'),parse_float=str)['D'].items()};CV=iv.sqrt(D[2]**2-1)
# C analytic high Gaussian solenoidal, same original cube orbit and exact camera scales.
pre=list(setup(M));ip,iq,il=pre[:3];pre[3]=pre[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:]
old=json.loads((BASE/'fn_history_signed_conditional/R4_SIGNED_NEUTRAL_RESIDUAL_NOMINAL.json').read_text())['records']
rots=[]
for t in permutations(range(3)):
 for sg in product((-1,1),repeat=3):rots.append(tuple(ix[tuple(sg[j]*q[t[j]]for j in range(3))]for q in CAM['B']))
assert len(set(rots))==24
ctx=(M,pre,K,m,s,[z*z for z in ss],neg,old,rots)
# Adapt exactly the algebra, not the fixed R5 parameters.
import inspect
source=inspect.getsource(orig_residual).replace('u=Fr(5,3);r=Fr(str(PARAM[5][0]))','u=F(float(M.u));r=F(float(M.rs[0]))')
globals0=dict(orig_residual.__globals__);globals0['F']=F;exec(source,globals0);residual=globals0['residual_coeff']
def C_eval():
 rows=[]
 for pair in range(3):
  P0,_=build(ctx,0,pair);Q=wick(ctx,P0);den=math.prod(ctx[5]);part=defaultdict(lambda:I(0));mean=I(0);audit=[]
  for n in (2,4,6):
   if not any(len(t)==n for t in Q):continue
   f0,f1,RR=residual(ctx,Q,n);a0,aa0=native_norm(ctx,f0,3);a1,aa1=native_norm(ctx,f1,2);part[n+2]+=a0;part[n]+=a1
   moments=defaultdict(F)
   for t,z in RR.items():
    if t:moments[len(t)]+=z*z*math.prod(s[i]for i in t)*math.prod(math.factorial(n)for n in Counter(t).values())/den
   for k,z in moments.items():part[k]+=iv.sqrt(ii(z))
   mean+=ii(RR.get((),0))/iv.sqrt(ii(den));audit.append([n,up(a0),up(a1),aa0,aa1])
  mu0=ii(Q.get((),0))/iv.sqrt(ii(den))-mean;sigma=iv.sqrt(sum(x*x for x in part.values()))
  row=dict(pair=[2,4,5][pair],corrected_mean=[lo(mu0),up(mu0)],sd_upper=up(sigma),interval=[lo(mu0-CV*sigma),up(mu0+CV*sigma)],audit=audit)
  rows.append(row);print(row['pair'],row['corrected_mean'],row['sd_upper'],row['interval'],flush=True)
  (P/'C_BOUND.json').write_text(json.dumps(dict(scope='strict Gaussian rate analytic C; native binary-rate bridge pending; actual source constants exact',rows=rows),indent=2)+'\n')
def prep():
 # generic frozen binary input for reused native guarded Wick tools.
 with localcontext()as c0:
  c0.prec=120
  def dc(v):return str(Decimal(v.numerator)/Decimal(v.denominator))
  rates=[F(float(M.K[M.idx[k]]+M.m[0])) for k in CAM['B']]
  (P/'PARAM.txt').write_text(' '.join(dc(x)for x in [m,r,u]+ss+rates)+'\n')
  controls=json.load(open(BASE/'R4_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots'];hi=sorted(set(K)-{0})
  for row in controls:
   if row['config']!='energy' or row['reg']!=.0001:continue
   co=list(map(lambda x:F(float(x)),row['control_coeff']))
   (P/f"A_MIX_ROOT{row['held']}.txt").write_text(dc(g)+'\n'+'\n'.join(f'{k} {dc(co[j])} {dc(co[j+len(hi)])}'for j,k in enumerate(hi))+'\n')
 (P/'REPS.txt').write_text('\n'.join(' '.join(map(str,q))for q in W if q[0]>=q[1]>=q[2]>=0 and q[0]>0)+'\n')
if __name__=='__main__':
 prep();
 if len(sys.argv)>1 and sys.argv[1]=='C':C_eval()
