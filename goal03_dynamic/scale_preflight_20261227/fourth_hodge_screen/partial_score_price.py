"""Partial d=5/6 Gaussian projection center; true score orthogonality bound.
No new R1 contraction. Uses exact rank6 replay and rank5 inherited original checks.
"""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from math import comb,factorial as fac
here=Path(__file__).resolve().parent
sys.path[:0]=['/tmp/tirg-active/goal03_dynamic/density_hodge_second','/tmp/tirg-restore-addons/goal03_dynamic/density_hodge_product']
import euclid_full_residual as er
from euclid_full_residual import four,mass,ur,fmt
base=Path('/tmp/tirg-certificate-20261226')
orig=json.load(open(base/'euclid_combined_residual_bins.json'))
z5=json.load(open(here/'exact_rank5.json'));z6=json.load(open(here/'exact_rank6.json'))
alt=json.load(open(here/'audit_rank6_alt_bins.json'))
# max of two independently outward bins, not picking the better rounded result.
def mx(a,b):
 out=[]
 for r,t in zip(a,b):
  A={tuple(k):m for k,m,o in r};B={tuple(k):m for k,m,o in t}
  out.append([[list(k),max(A.get(k,0),B.get(k,0)),mass.orbits(k)]for k in sorted(A.keys()|B.keys())])
 return out
for k in 'RPT':z6[k]=mx(z6[k],alt[k])
def moment(B0):
 N={tuple(p):n for b in B0 for row in b for p,m,n in row}
 B=[[{tuple(p):F(m,n*comb(d,j)*(1<<104))for p,m,n in row}for j,row in enumerate(b)]for d,b in enumerate(B0)]
 g2=sum(fac(d)*b[0].get((0,0,0),0)for d,b in enumerate(B))
 v=four.fourth(B,N);g4=sum(v)
 g8v=four.transfer(B,four.transfer(B,[ur(x)for x in v]));g8=sum(x*x for x in g8v)
 sig=F('.4251917227372341')
 mu2=g2+sig*ur(sum(v[1:]))
 mu4=g4+sig*ur(g8-g4*g4)if g4*g4*(1+sig*sig)<=g8 else ur((1+sig*sig)*g8)
 return dict(gamma2=fmt(g2),gamma4=fmt(g4),gamma8=fmt(g8),muL2=fmt(ur(mu2)),muL4=fmt(ur(ur(mu4))))
# R0 without rank 5/6 solenoidal pieces, leaving gradient parts and other ranks.
B=list(orig['bins']);B[5]=z5['P'];B[6]=z6['P']
p=moment(B)
T=[ [[]for _ in range(d+1)] for d in range(6)]
T[4]=z5['T'];T[5]=z6['T'];t=moment(T)
G4=F(json.load(open(here.parent/'visible_stein_third/G_moments.json'))['true_L4'])
fee=F(t['muL4'])*G4
total=F(p['muL2'])+fee
old=F(json.load(open(here/'reprice_rank6.json'))['rms'])
out=dict(scope='partial fourth Gaussian Hodge center price (coarse product bound, no new full KL endpoint)',Rlow_plus_P=p,T=t,G4=str(G4),T_G_fee=fmt(fee),center_radius_upper=fmt(total/2),old_e_upper=fmt(old/2),improves=total<old)
(here/'partial_score_price.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
