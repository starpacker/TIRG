"""Use exact subset-momentum transfer on joint tensor products T4⊗G.
No signed cancellations assumed; conservative physical ||T4 G||_2 pricing.
"""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from math import comb,factorial as fac
here=Path(__file__).resolve().parent
sys.path[:0]=['/tmp/tirg-active/goal03_dynamic/density_hodge_second','/tmp/tirg-restore-addons/goal03_dynamic/density_hodge_product']
from euclid_full_residual import four,mass,ur,fmt
z5=json.load(open(here/'exact_rank5.json'));z6=json.load(open(here/'exact_rank6.json'))
raw=json.load(open(here.parent/'visible_stein_third/G_bins.json'))
G=[[{tuple(p):F(v)for p,v,n in row}for row in a]for a in raw]
N={tuple(p):n for a in raw for row in a for p,v,n in row}
T=[ [[]for _ in range(d+1)]for d in range(6)];T[4]=z5['T'];T[5]=z6['T']
TB=[[{tuple(k):F(m,n*comb(d,j)*(1<<104))for k,m,n in row}for j,row in enumerate(a)]for d,a in enumerate(T)]
N.update({tuple(k):n for a in T for row in a for k,m,n in row})
def sqrtmass(B):return [ur(fac(d)*a[0].get((0,0,0),0))for d,a in enumerate(B)]
def sqsum(z):return sum(x*x for x in z)
tp=four.transfer(G,sqrtmass(TB));gp=four.transfer(TB,sqrtmass(G))
g2=min(sqsum(tp),sqsum(gp))
q1=four.transfer(G,four.transfer(G,[ur(x)for x in four.fourth(TB,N)]))
q2=four.transfer(TB,four.transfer(TB,[ur(x)for x in four.fourth(G,N)]))
q3=four.transfer(G,four.transfer(TB,[min(a,b)for a,b in zip(tp,gp)]))
q4=four.transfer(TB,four.transfer(G,[min(a,b)for a,b in zip(tp,gp)]))
g4=min(sqsum(q)for q in [q1,q2,q3,q4])
sig=F('.4251917227372341')
mu2=g2+sig*ur(g4-g2*g2)if g2*g2*(1+sig*sig)<=g4 else ur((1+sig*sig)*g4)
prior=json.load(open(here/'partial_score_price.json'))
total=F(prior['Rlow_plus_P']['muL2'])+ur(mu2)
out=dict(scope='joint tensor-norm transfer; physical action smaller than tensor norm, no claim of signed cancellation',gamma2=fmt(g2),gamma4=fmt(g4),mu_product_L2=fmt(ur(mu2)),partial_new_center_radius=fmt(total/2),old_e_upper=prior['old_e_upper'],improves=total/2<F(prior['old_e_upper']))
(here/'mixed_score_price.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
