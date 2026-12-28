from pathlib import Path
import json
from mpmath import iv
from math import nextafter,inf
P=Path(__file__).parent;iv.dps=45
def I(s):return iv.mpf(str(s))
def U(x):return nextafter(float(x.b),inf)
D={2:I('1.74372')}
for p in [3,4,6,8]:
 f=P/(f'DENSITY_P{p}_1000.json' if p==3 else f'DENSITY_P{p}_WIDE_500.json')
 D[p]=I(json.loads(f.read_text(),parse_float=str)['row']['Lp_density_upper'])
out=[]
for row in json.loads((P/'B_BOUND.json').read_text(),parse_float=str)['rows']:
 a=I(row['Gaussian_L2_interval'][1]);b=I(row['Gaussian_L4_upper'])
 vals={str(p):U(iv.sqrt(v)*iv.exp((1-I(2)/p)*iv.ln(a)+I(2)/p*iv.ln(b)))for p,v in D.items()}
 out.append(dict(pair=row['pair'],Gibbs_L2_upper_by_p=vals,best_p=min(vals,key=vals.get),best_upper=min(vals.values())))
cv=[]
for row in json.loads((P/'C_VECTOR.json').read_text(),parse_float=str)['rows']:
 a=iv.sqrt(I(row['E_gaussian_C2']));b=iv.sqrt(iv.sqrt(I(row['E_gaussian_C4'])))
 vals={str(p):U(iv.sqrt(v)*iv.exp((1-I(2)/p)*iv.ln(a)+I(2)/p*iv.ln(b)))for p,v in D.items()}
 cv.append(dict(pair=row['pair'],Gibbs_C_L2_upper_by_p=vals,best_upper=min(vals.values())))
j=dict(scope='true frozen R5 density Lp interpolation; b conservative Gaussian L4 still weak; C alternative ideal exact OU divergence vector Hminus1 only',D_Lp={str(p):U(v)for p,v in D.items()},b=out,C=cv)
(P/'INTERPOLATION.json').write_text(json.dumps(j,indent=2)+'\n');print(json.dumps(j,indent=2))
