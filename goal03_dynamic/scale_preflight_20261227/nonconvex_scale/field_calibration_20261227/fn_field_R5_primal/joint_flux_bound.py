"""Directed full a+t*b positive flux norm (fixed t=.6), no inverse sign shortcut."""
from decimal import Decimal,localcontext,ROUND_CEILING
from pathlib import Path
from fractions import Fraction
from math import nextafter,inf
from collections import defaultdict
from hodge_fourth import graphs,I,U,iv
import json
P=Path(__file__).parent;Q=P if (P/'POS1.block').is_file() else P.parent/'fn_history_signed_conditional/a_hodge_flux_v1/full_positive_orbits';t=Decimal('.6')
def exact_up(x):
 f=Fraction(nextafter(float(x),inf));return iv.mpf(f.numerator)/f.denominator
chunks=[P/'A_FULL_ZERO_00.block',P/'A_FULL_ZERO_01.block',Q/'POS1.block',Q/'POS2.block']
A=json.loads((P/'A_FULL_MERGED_BOUND.json').read_text());bridge=json.loads((P/'HODGE_RATE_BRIDGE.json').read_text())['rows'][0]
lowpath=P/'R5_A_HODGE_SIGNED_ASSEMBLY.json'
if not lowpath.exists():lowpath=P.parent/'fn_history_signed_conditional/a_hodge_flux_v1/R5_A_HODGE_SIGNED_ASSEMBLY.json'
L0=json.loads(lowpath.read_text())['rows']
D={2:I('1.205727436382'),4:I('1.532160859907'),6:I('1.995267486160'),8:I('2.778613830253')};out=[]
with localcontext()as ctx:
 ctx.prec=100;ctx.rounding=ROUND_CEILING
 base=defaultdict(Decimal)
 for f in chunks:
  for l in f.read_text().splitlines():
   j,n,r,k,v=l.split();base[int(j),int(n),int(r),int(k)]+=Decimal(v)
 for root in (0,1):
  result=P/f'JOINT_FLUX_ROOT{root}.json';block=P/f'JOINT_FLUX_ROOT{root}.block'
  if not result.exists() or not result.stat().st_size:continue
  j=json.loads(result.read_text(),parse_float=Decimal)
  M={ (n,r,k):v for (z,n,r,k),v in base.items()if z==root}
  for l in block.read_text().splitlines():
   n,r,k,b,x,xa=l.split();key=tuple(map(int,(n,r,k)));M[key]=max(Decimal(0), M.get(key,Decimal(0))+t*t*Decimal(b)+2*t*(Decimal(x)+Decimal('1e-8')*Decimal(xa)))
  bs=defaultdict(Decimal)
  for (n,r,k),v in M.items():bs[n,r]+=v*v
  z={};V=Decimal(0);details=[]
  for a,b in zip(A['rows'][root]['chaos'],j['rows']):
   n=a['degree'];assert n==b['degree'];v=Decimal(a['variance_upper'])+t*t*b['B_var_upper']+2*t*(b['cross_mean']+Decimal('1e-8')*b['cross_abs_mass']);assert v>=0;V+=v
   z[n]=[I(v*v)]+[I(bs[n,r]*(1+Decimal('1e-18')))for r in range(1,n+1)];details.append(dict(degree=n,variance_upper=str(v),charge_squares=[str(bs[n,r])for r in range(1,n+1)]))
  a=iv.sqrt(I(V));b=iv.sqrt(iv.sqrt(graphs(z)[0]));err=I(str(t))*exact_up(bridge['Wdiff_Gibbs_L2_upper']);high={str(p):U(iv.sqrt(d)*iv.exp((1-I(2)/p)*iv.ln(a)+I(2)/p*iv.ln(b))+err)for p,d in D.items()}
  low=exact_up(L0[root]['low_Hminus1_flux_upper']);best=min(high.values());norm2=exact_up(best)**2+low**2;out.append(dict(root=root,t=str(t),Gaussian_joint_high_L2_upper=U(a),Gaussian_joint_high_L4_upper=U(b),high_Gibbs_norm_bounds=high,low_Gibbs_norm_upper=float(low.b),actual_inverse_cross_upper=U(norm2/(4*I(str(t)))),details=details))
 (P/'JOINT_FLUX_BOUND.json').write_text(json.dumps(dict(scope='fixed t=.6 actual a+t b high flux plus orthogonal low a; true inverse signed upper via projection contraction, no gate',rows=out),indent=2)+'\n');print(out)
