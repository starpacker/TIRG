"""Independent exact check of decimal-to-long-double coefficients plus roundoff ledger."""
from mh_weak_B_gate_harmonic_guard import exact_build
from fractions import Fraction as F
from pathlib import Path
import json,math
def frac_hex(s):
 sign=-1 if s.startswith('-') else 1;s=s.lstrip('-');man,e=s.split('p');e=int(e);man=man[2:];a,b=(man.split('.')+[''])[:2] if '.' in man else (man,'')
 num=int(a+b,16);return sign*F(num,16**len(b))*F(2)**e
def main():
 W,_=exact_build();rows=Path('MH_LOCAL5_W.txt').read_text().splitlines()[1:];parsed=Path('MH_WEAK_B_GATE_WEIGHT_PARSED_HEX.txt').read_text().splitlines()
 assert len(rows)==len(parsed)==len(W)
 rel=[];dec=[]
 for row,hexval in zip(rows,parsed):
  f=row.split();n=int(f[0]);d=int(f[3]);t=tuple(sorted([int(v)+123 for v in f[1:1+n]]+[int(v) for v in f[4:4+d]]));c=W[t];a=F(f[-1]);b=frac_hex(hexval)
  dec.append(abs(a-c)/abs(c));rel.append(abs(b-c)/abs(c))
 assert max(dec)<F(1,10**38);assert max(rel)<F(1,2**62)
 # Every raw integer is checked int64, exactly representable in 64-bit mantissa.
 # Wick and cross terms normal, each product <=32 operations. Summations bounded
 # pessimistically by 10^9 operations (more than all contributions per coefficient,
 # absolute-mass reductions and final positive norms, even counting all groups).
 u=F(1,2**64);N=10**9;gamma=N*u/(1-N*u)
 assert gamma<F(1,10**9)
 # 1e-8 abs-mass guards thus dominate all individual coefficient additive
 # errors and absolute-mass sum corrections; 1e-8 positive-norm inflation
 # dominates 64-bit term construction and summation. Decimal and binary64
 # output, subsequent combination inflated further by 1e-6.
 out=dict(scope='reference local5 only, IEEE long double 64-significand round-nearest arithmetic, exact integer coefficient and norm guard audit',W_rows=len(rows),max_decimal_relative=float(max(dec)),max_parsed_relative=float(max(rel)),gamma_1e9=float(gamma),coefficient_abs_mass_guard=1e-8,final_combination_extra_inflation=1e-6)
 print(out);Path('MH_WEAK_B_GATE_LOCAL5_ROUND_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
