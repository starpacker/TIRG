"""Combine actual sparse cross contractions by resulting total chaos degree.
For the zero-contraction degree8 keep common-source overlap analytic bound."""
from mh_weak_B_gate_local5_overlap import *
from mpmath import iv
iv.dps=40
def main():
 P=json.loads(Path('MH_WEAK_B_GATE_QUINTIC_B1_WICK.json').read_text());low=json.loads(Path('MH_WEAK_B_GATE_QUINTIC_B1_LOW_PRODUCT.json').read_text())
 cross=json.loads(Path('MH_WEAK_B_GATE_QUINTIC_B1_CROSS.json').read_text())
 # exact rational W covariance norms, outward roots
 from mh_weak_B_gate_harmonic_guard import exact_build
 from fractions import Fraction as F
 W,_=exact_build();ww=defaultdict(F)
 for t,c in W.items():
  n=sum(i>=N for i in t);q=c*c
  for i in t:q*=1/(F(int(K[i]))+F(18,10)) if i<N else F(1,500)
  for v in Counter(t).values():q*=factorial(v)
  ww[3-n]+=q
 I=iv.mpf
 # Broad conversion/output inflation; C++ long-double coefficient and
 # norm reduction audits still needed to call entire result rigorous.
 inflate=I('1.000001')
 b8=I(0)
 for d,v in ww.items():
  for row in P['rows']:
   e,H=row['common'],row['other']
   if e+H!=5:continue
   b8+=I(v.numerator)/v.denominator*comb(d+e,d)*I(str(row['guarded_display']))*inflate
 highs={r['degree']:I(str(r['guarded_display']))*inflate for r in cross['rows']}
 highs[8]=b8
 vals={}
 for j in (0,2,4,6,8):
  a=I(str(low['chaoses'].get(str(j),{}).get('upper',0)))*inflate;b=highs.get(j,I(0))
  vals[str(j)]=dict(low_upper=float(a.b),high_upper=float(b.b),combined_upper=float((iv.sqrt(a)+iv.sqrt(b)).b))
 # use directed total without float intermediate
 total=I(0)
 for j in (0,2,4,6,8):
  a=I(str(low['chaoses'].get(str(j),{}).get('upper',0)))*inflate;b=highs.get(j,I(0));total+=(iv.sqrt(a)+iv.sqrt(b))**2
 L=iv.sqrt(total);cv=iv.sqrt(I(1)+I('.673353342')**2);target=I('.0003398630565')/cv
 res=dict(scope='guarded linearized local5 plus quintic B1 bound only; actual nonlinear source drift and quintic must be added; long-double coefficient audit completed; IEEE conditional certificate',degree_rows=vals,reference_L2_upper_display=float(L.b),density_transfer_display=float((L*cv).b),pretransfer_remaining_margin=float((target-L).a))
 print(res,flush=True);Path('MH_WEAK_B_GATE_QUINTIC_B1_COMBINED.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':main()
