"""Actual R5 K_B sign ledger, matched Gaussian-solenoidal a and ideal OU b.
All C signs and vector cross/norm evidence strict; no new physical samples.
"""
import json
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
from math import nextafter,inf
iv.dps=60;I=iv.mpf;P=Path(__file__).parent
def q(x):return I(x.numerator)/x.denominator
def U(x):return I(str(nextafter(float(x),inf)))
def L(x):return I(str(nextafter(float(x),-inf)))
def up(x):return nextafter(float(x.b),inf)
def lo(x):return nextafter(float(x.a),-inf)
# Frozen binary actual Gibbs density, exact m matches root C.
d=json.loads((P/'fn_field_R5_primal/DENSITY_P2_HAT_1000.json').read_text());m=F(d['target']);r=F('-1.9815948315247183');rb=F(-4462154872427011,2251799813685248);u=F(5,3);ub=F(7505999378950827,4503599627370496)
K=[9*(i*i+j*j+k*k)for i in range(-5,6)for j in range(-5,6)for k in range(-5,6)if i*i+j*j+k*k<=25];N=len(K);S=sum(1/(F(k)+m)for k in K)
D=U(d['Lp_density_upper']);CV=iv.sqrt(D*D-1);ell=m-r-u*S/2
# Validate exact high solenoidal coefficient identity from triad symmetry.
checks=0
for ka in sorted(set(K)-{0}):
 for kb in sorted(set(K)-{0}):
  for kc in sorted(set(K)-{0}):
   cp=F(kb+kc-ka,2);cq=F(ka+kc-kb,2);cl=F(ka+kb-kc,2);la,lb,lc=[F(k)+m for k in (ka,kb,kc)]
   assert cp-(la*cp+lb*cq+lc*cl)/(la+lb+lc)==(lb*(kb-ka)+lc*(kc-ka))/(la+lb+lc)
   checks+=1
C=json.loads((P/'R5_PASSIVE_C_GAUSSIAN_HODGE_TRIAL.json').read_text())['rows']
mixed={z['pair']:z for z in json.loads((P/'R5_PASSIVE_C_HODGE_MIXED_OVERLAP.json').read_text())['rows']}
assert set(mixed)=={2,4}
for z in C:
 if z['pair'] in mixed:
  w=mixed[z['pair']]
  assert w['sd_upper']<=z['residual_sd_upper']
  z['corrected_mean_interval']=w['corrected_mean_interval']
  z['residual_sd_upper']=w['sd_upper']
A=json.loads((P/'fn_field_R5_primal/A_FULL_MERGED_BOUND.json').read_text())
L0=json.loads((P/'fn_history_signed_conditional/a_hodge_flux_v1/R5_A_HODGE_SIGNED_ASSEMBLY.json').read_text())['rows']
B=json.loads((P/'fn_field_R5_primal/HODGE_FOURTH_BOUND.json').read_text())['rows']
G=json.loads((P/'fn_field_R5_primal/HODGE_CROSS_BOUND.json').read_text())['rows']
# Known directed A high upper from A_FULL_MERGED_BOUND, conservatively round.
# Audit values by parsing numeric records rather than nominal Gram.
assert A['covered_modes']==514 if isinstance(A['covered_modes'],int) else len(A['covered_modes'])==514
AA=A.get('rows') or A.get('roots') or A.get('results')

assert D.a>0 and len(C)==3 and len(AA)==2 and len(L0)==2 and len(B)==3 and len(G)==6
rows=[]
for root in range(2):
 ah=U(AA[root]['best_upper']);al=U(L0[root]['low_Hminus1_flux_upper']);an=iv.sqrt(ah*ah+al*al)
 for i,z in enumerate(C):
  pair=z['pair'];gg=z['gaussian'];cm=z['corrected_mean_interval'];sd=U(z['residual_sd_upper'])
  nx=sum((I(n)+iv.sqrt(I(N*n*(n-1))))*iv.sqrt(U(v))/q(n*m)for n,v in ((int(k),x)for k,x in gg['variance_by_degree'].items()))
  dmean=max(abs(gg['mean_lower']-cm[1]),abs(gg['mean_upper']-cm[0]))+1e-12
  cub=q(F(6)/u)*(U(dmean)+sd+q(abs(ell))*nx)
  fee=D*(q(abs(rb-r)+abs(ub-u)*S/2)*nx+q(abs(ub-u)/6)*cub)+I('1e-12')
  C_lo=L(cm[0])-CV*sd-fee;C_hi=U(cm[1])+CV*sd+fee
  bridge=U(float(B[i].get('rate_bridge_upper','0')))
  bn=U(B[i]['best_Hminus1_upper'])+bridge
  cross=next(x for x in G if x['root']==root and x['pair']==pair)['actual_Gibbs_cross_interval']
  gl=L(cross[0])-an*bridge;gu=U(cross[1])+an*bridge
  rad=an*bn/2
  # A,b fluxes common delta=-div, so positive signed source cross.
  lo0=C_lo+gl/2-rad;hi0=C_hi+gu/2+rad
  rows.append(dict(root=root,pair=pair,actual_C_interval=[lo(C_lo),up(C_hi)],a_flux_norm_upper=up(an),b_flux_norm_upper=up(bn),actual_flux_cross_interval=[lo(gl),up(gu)],inverse_cross_interval=[lo(gl/2-rad),up(gu/2+rad)],actual_full_static_KB_interval=[lo(lo0),up(hi0)],strict_sign='negative' if float(hi0.b)<0 else 'positive' if float(lo0.a)>0 else 'unresolved'))
  print(rows[-1],flush=True)
out=dict(scope='actual R5 binary even passive Gibbs full static first-order B coefficient via fixed Gaussian-solenoidal and ideal OU controls, true double Hodge PSD signed correction; not physical finite-drive KL or theta or Gate D',analytic_neutral_triad_checks=checks,density_CV_upper=up(CV),rows=rows)
(P/'R5_ACTUAL_KB_HODGE_MIXED_LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
