"""Directed actual common-rho harmonic quadratic insertion aggregator."""
from fractions import Fraction as F
from mpmath import iv
from pathlib import Path
import json
from math import nextafter,inf
iv.dps=50
def I(v):
 v=F(v);return iv.mpf(v.numerator)/v.denominator
def read(p):return json.loads(Path(p).read_text(),parse_float=F)
def up(x):return nextafter(float(x.b),inf)
rho=read('MH_WEAK_B_FOURSTEP_RHO_MOMENTS.json');score=read('MH_WEAK_B_FOURSTEP_QUADRATIC_SCORE_BOUND.json')
def agg(one,twin,filename,scope):
 base={r['weight']:r for r in one if r['full']};tt=[r for r in twin if r['full']][0]
 w4=iv.sqrt(iv.sqrt(I(base['base']['actual_poly_L4'])**4+I(tt['actual_poly_L4'])**4))
 out={}
 for name,key in [('J','T_L4'),('combined','combined_T_L4')]:
  f=I(score[key])*I(rho['rho_L4'])**2
  direct=f*I(base['outer']['actual_poly_L4'])/2
  outer=f*w4
  out[name]=dict(direct=up(direct),actual_K_insertion=up(outer),sum=up(direct+outer))
 res=dict(scope=scope,twin_hold_mixture_L4=up(w4),prices=out)
 Path(filename).write_text(json.dumps(res,indent=2)+'\n');print(res)
agg(read('MH_WEAK_B_FOURSTEP_QUADRATIC_HARMONIC_GATE.json')['rows'],read('MH_WEAK_B_FOURSTEP_QUADRATIC_HARMONIC_TWIN.json')['rows'],'MH_WEAK_B_FOURSTEP_QUADRATIC_HARMONIC_ACTUAL.json','strict actual full quadratic insertion of harmonic U only times common conditional centered rejection rho, genuine independent K neighbors, score L4 and rho L4, no remaining nonlinear U, OU-gradient or mixed bulk terms')
if Path('MH_WEAK_B_FOURSTEP_QUADRATIC_NN_LINEAR_GATE.json').exists():
 agg(read('MH_WEAK_B_FOURSTEP_QUADRATIC_NN_LINEAR_GATE.json')['rows'],read('MH_WEAK_B_FOURSTEP_QUADRATIC_NN_LINEAR_TWIN.json')['rows'],'MH_WEAK_B_FOURSTEP_QUADRATIC_NN_LINEAR_ACTUAL.json','strict actual linear Wick part of nonlinear U_N quadratic insertion times common conditional rho')
