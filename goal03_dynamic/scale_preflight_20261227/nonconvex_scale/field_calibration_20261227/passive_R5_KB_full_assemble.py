"""Directed final ledger: pair2 two-stage C Poisson and signed joint flux
upper, pair4/5 previous full ledger. Pays both true generator mismatch
and camera rate C bridge for all pairs."""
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
def load(p):return json.loads((P/p).read_text())
d=load('fn_field_R5_primal/DENSITY_P2_HAT_1000.json');m=F(d['target']);r=F('-1.9815948315247183');rb=F(-4462154872427011,2251799813685248);u=F(5,3);ub=F(7505999378950827,4503599627370496)
K=[9*(i*i+j*j+k*k)for i in range(-5,6)for j in range(-5,6)for k in range(-5,6)if i*i+j*j+k*k<=25];N=len(K);S=sum(1/(F(k)+m)for k in K);D=U(d['Lp_density_upper']);CV=iv.sqrt(D*D-1);ell=m-r-u*S/2
Old=load('R5_ACTUAL_KB_HODGE_MIXED_LEDGER.json')['rows'];C0=load('R5_PASSIVE_C_GAUSSIAN_HODGE_TRIAL.json')['rows'][0]['gaussian'];C1=load('R5_PASSIVE_C_HODGE_MIXED_OVERLAP.json')['rows'][0];C2=load('R5_C_SECOND_POISSON.json')['row'];joint=load('fn_field_R5_primal/JOINT_FLUX_BOUND.json')['rows'];bridges=load('fn_field_R5_primal/HODGE_RATE_BRIDGE.json')['rows']
def mean_dist(a,b):return U(max(abs(a[0]-b[1]),abs(a[1]-b[0]))+1e-15)
def fee(G,sd,mean):
 nx=sum((I(n)+iv.sqrt(I(N*n*(n-1))))*iv.sqrt(U(v))/q(n*m)for n,v in ((int(k),x)for k,x in G['variance_by_degree'].items()))
 cub=q(F(6)/u)*(mean+sd+q(abs(ell))*nx)
 return D*(q(abs(rb-r)+abs(ub-u)*S/2)*nx+q(abs(ub-u)/6)*cub)
# Two Poisson defects T1 and T2 computed with decimal generator;
# D2_old=-T1+constant, Q2 is its selected centered degree2/4 component;
# Dnew=Dold−Q2−T2. Therefore SD(T2) ≤ SD(Dold)+SD(Q2)+SD(Dnew).
cm=C1['corrected_mean_interval'];gm=[C0['mean_lower'],C0['mean_upper']]
sd1=U(C1['sd_upper']);sd2=U(C2['sd_upper']);G2=C2['secondary_poisson_source_gaussian']
f1=fee(C0,sd1,mean_dist(gm,cm));f2=fee(G2,sd1+U(G2['sd_upper'])+sd2,mean_dist(cm,C2['mean_interval']))
# V physical high-only vector coefficients no larger than 2*Kmax*g;
# per component convolution <= ||X||², hence ||V|| ≤ 2*Kmax*|g|√N ||X||².
# |g|<.02; Gaussian E||X||^8^(1/4) ≤ 105^(1/4) S by Minkowski on real
# orthonormal coordinates, then actual density L2 Cauchy.
vnorm=I(2)*max(K)*I('.02')*iv.sqrt(N)*iv.sqrt(D)*iv.sqrt(iv.sqrt(105))*q(S)
ff=f1+f2+I('1e-12')
rows=[]
for z in Old:
 root=z['root'];pair=z['pair'];rate=U(next(x for x in bridges if x['pair']==pair)['Wdiff_Gibbs_L2_upper']);vc=vnorm*rate
 if pair==2:
  cm2=C2['mean_interval'];cl=L(cm2[0])-CV*sd2-ff-vc;cu=U(cm2[1])+CV*sd2+ff+vc
  # joint same-sign projection norm pays native b bridge,
  # upper via ||Y+t F_b||^2/(4t); retain previous negative lower bound.
  iu=min(U(joint[root]['actual_inverse_cross_upper']).b,U(z['inverse_cross_interval'][1]).b)
  il=L(z['inverse_cross_interval'][0]);lo0=cl+il;hi0=cu+iu
  row=dict(root=root,pair=pair,actual_C_interval=[lo(cl),up(cu)],inverse_cross_interval=[lo(il),up(iu)],actual_full_static_KB_interval=[lo(lo0),up(hi0)],strict_sign='negative' if hi0.b<0 else 'unresolved',parameter_fee1_upper=up(f1),parameter_fee2_upper=up(f2),C_rate_bridge_upper=up(vc),method='second C Poisson plus full signed joint flux')
 else:
  l0=L(z['actual_full_static_KB_interval'][0])-vc;h0=U(z['actual_full_static_KB_interval'][1])+vc
  row=dict(z,actual_C_interval=[lo(L(z['actual_C_interval'][0])-vc),up(U(z['actual_C_interval'][1])+vc)],actual_full_static_KB_interval=[lo(l0),up(h0)],strict_sign='negative' if h0.b<0 else 'positive' if l0.a>0 else 'unresolved',C_rate_bridge_upper=up(vc))
 rows.append(row);print(row,flush=True)
assert all(x['strict_sign']!='unresolved' for x in rows)
out=dict(scope='actual R5 continuous calibrated even passive, full static first-order B coefficients for both frozen roots; not active finite-drive KL, theta, or Gate D',density_CV_upper=up(CV),V_Gibbs_L2_upper=up(vnorm),strict_count=6,rows=rows)
(P/'R5_ACTUAL_KB_FULL_LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
