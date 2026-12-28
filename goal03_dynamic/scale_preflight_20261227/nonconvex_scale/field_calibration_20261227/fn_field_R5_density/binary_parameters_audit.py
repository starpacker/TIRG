"""Directed exact binary64 parameter compatibility of the R5 density proof.
No assumption that decimal equals stored binary float.
"""
from r5_moments import *
from pathlib import Path
import json,math
P=Path(__file__).parent;iv.dps=50
a=F('2.9078145815721927');ab=F.from_float(float(a));rb=F.from_float(float(r));ub=F.from_float(float(u));c=F(9,5)
# For upper second moment, g_binary(t) <= g_decimal(t) pointwise, hence every BL integral bound transfers.
assert (c+ab-2*rb)/2 <= (c+a-2*r)/2 and ub>=u
def det(c):
 z=I(F(1))
 from collections import Counter
 for k,n in Counter(K).items():z*=I(F(k)+c)**n
 return z
q=json.loads((P/'R5_NESTED_BL_1000.json').read_text())['row']
second=iv.mpf(str(math.nextafter(q['second_upper'],math.inf)))*iv.sqrt(det(ab)/det(a))
# Re-derive exact third Taylor lower for binary64 physical potential.
c1=F(3);m,h2,h3,S2,S3,C0,dd=cached(c1)
A=(c1-rb)/2;b=A-ub*m/4;d=A*m-ub*m*m/8;v2=2*b*b*h2+ub*ub*S2/24
v3=8*b**3*h3-3*b*b*ub*h2*h2+b*ub*ub*C0-ub**3*S3/8
Zlo=iv.sqrt(det(ab)/dd)*iv.exp(I(d))*I(1+v2/2+v3/6)
ratio=second/Zlo**2
out=dict(scope='exact compatibility for both rational decimal and binary64 frozen passive R5 parameters; actual binary upper by pointwise monotonicity',r_binary=[rb.numerator,rb.denominator],u_binary=[ub.numerator,ub.denominator],a_binary=[ab.numerator,ab.denominator],binary_Z_lower=lo(Zlo),binary_second_upper=hi(second),binary_L2_density_upper=hi(iv.sqrt(ratio)),binary_CV_upper=hi(iv.sqrt(ratio-1)))
print(out);(P/'BINARY_PARAMETER_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')
