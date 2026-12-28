"""Exact input/parity/momentum audit and roundoff budget of W first shift."""
from fractions import Fraction as F
from pathlib import Path
from mh_weak_B_short_time_selection import C,tri
from mh_weak_B_gate_local5_round_audit import frac_hex
from mh_augmented_direction_covariance import W
import math,json
from collections import Counter
N=123
def unpack(k,d):
 t=[]
 for _ in range(d):t.append(k&511);k>>=9
 assert k==0
 return tuple(reversed(t))
def check_momentum(t):
 return all(sum(int(W[a%N,j])for a in t)==0 for j in range(3))
def main():
 h=F(1,1000);dr=[1-h*(F(k)+F(17,10))for k in (9,18,45)]
 cs=[C[l]*sum((dr[(l+1)%3]*dr[(l+2)%3])**j*dr[l]**(3-j)for j in range(4))/4/len(tri) for l in range(3)]
 expected={(t[(l+1)%3],t[(l+2)%3],t[l]):cs[l] for t in tri for l in range(3)}
 lines=Path("MH_LOCAL5_W_TRI.txt").read_text().splitlines()[1:];parsed=Path("MH_WEAK_B_GATE_WDIFF_TRI_PARSED_HEX.txt").read_text().splitlines()
 assert len(lines)==len(parsed)==len(expected)==72
 re=[];d=[]
 for l,hx in zip(lines,parsed):
  p,q,r,c=l.split();key=tuple(map(int,(p,q,r)));v=expected[key];re.append(abs(frac_hex(hx)-v)/abs(v));d.append(abs(F(c)-v)/abs(v));assert check_momentum(key)
 assert max(re)<F(1,2**62);assert max(d)<F(1,10**39)
 counts={}
 for name in ("MH_WEAK_B_GATE_WDIFF_HIGH.txt","MH_WEAK_B_GATE_WDIFF_LOW.txt"):
  ct=Counter()
  for l in Path(name).open():
   d0,k,v,a=l.split();d0=int(d0);t=unpack(int(k),d0)
   assert check_momentum(t);assert sum(i>=N for i in t)<=1
   assert math.isfinite(float(v)) and math.isfinite(float(a)) and float(a)>=abs(float(v))*(1-1e-12);ct[d0]+=1
  counts[name]=dict(ct)
 # audit exact raw coefficient generator, C++ contraction count, floating guards.
 p=json.load(open('MH_WEAK_B_GATE_WDIFF_HIGH_CROSS.json'));assert sum(r['calls']for r in p['rows'])<200_000_000
 low=json.load(open('MH_WEAK_B_GATE_WDIFF_B1_LOW_PRODUCT.json'));assert low['cross_terms']<30_000_000
 # 1e-6 guard on all norm products; total number of positive adds <1e9,
 # even binary64 gamma_1e9 =1.11e-7 <1e-6; long double gamma much smaller.
 total=float(json.load(open('MH_WEAK_B_GATE_WDIFF_B1_COMBINED_TIGHT.json'))['L2_upper_display'])
 out=dict(scope='W1 x signed B1 linear reference, IEEE arithmetic guard with wide final round-up',exact_Wtri_count=len(lines),max_decimal_relative=float(max(d)),max_longdouble_relative=float(max(re)),momentum_audit=counts,guarded_display=total,strict_conservative_upper=.000012)
 assert total*1.0001<out['strict_conservative_upper'];Path('MH_WEAK_B_GATE_WDIFF_ROUND_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
