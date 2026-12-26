"""All-even-degree reference score discrepancy bound; exact rational outward price.
Does NOT integrate high-degree conditional reference or bound actual current.
"""
import json
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
here=Path(__file__).resolve().parent
M=json.load(open(here/'potential_moments.json'))['mu_Lp']
G=json.load(open(here/'G_moments.json'))
G2,G4=F(G['true_L2']),F(G['true_L4'])
s=F('.008325572125495410659')
grid=10**25
def root(x):
 a=isqrt(x*grid*grid//1)
 return F(a+(a*a<x*grid*grid),grid)
def up(x):
 n=-((-x*10**18)//1);return f'{n//10**18}.{n%10**18:018d}'
# Demonstrate two rational elementary checks used in the uniform eta bound.
# e^(5/4)<7/2 via series plus geometric remainder (after n=16).
x=F(5,4);p=sum(x**j/__import__('math').factorial(j)for j in range(17))
u=p+(x**17/__import__('math').factorial(17))/(1-x/18)
assert u<F(7,2)
# 4 exp(-1/4)-3 >1/9 by alternating third order.
assert 4*(1-F(1,4)+F(1,32)-F(1,384))-3>F(1,9)
rows={}
for m in (2,4,6,8,12,16,32,64,128,256,512,1024,2048,4096,8192,16384,32768):
 a=F(m,4)
 vals=[(min(F(1),(F(v)/a)**int(j)),int(j))for j,v in M.items()]
 prob,j=min(vals)
 bound=min(9*G2,G2*F(7,8)**m+9*G4*root(root(prob)))
 rows[str(m)]=dict(cut=str(a),tail_probability=up(prob),moment=j,score_error_L2_upper=up(bound),true_hidden_score_total_L2_upper=up(s+bound))
ret=dict(scope='rigorous but coarse score price conditional polynomial degree m; this does not price conditional expectation or true projected current',eta_global_bound=9,central_factor='(7/8)^m',rows=rows)
(here/'polynomial_reference_price.json').write_text(json.dumps(ret,indent=2)+'\n')
print(json.dumps(ret,indent=2))
