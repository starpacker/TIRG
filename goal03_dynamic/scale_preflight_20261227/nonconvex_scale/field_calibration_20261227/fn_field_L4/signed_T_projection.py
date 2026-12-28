"""Density Hilbert projection using exact E T L and E[D L] lower.
No new physical observations, retains old CV upper.
"""
from pathlib import Path
import json,math
from signed_T_density import *
P=Path(__file__).parent
rows=json.loads((P/'TAYLOR4_COMPARISON.json').read_text())['rows'];cs=[F(str(r['target']))for r in rows];table={c:cache_trial(c)for c in cs}
out=[]
for r,c in zip(rows,cs):
 m,var,c2,c4=Tpoly(c);v2,v3,v4,M,pre=cumul(c,c,1,table)
 Zhi=min((evaluate((v2,v3,v4,M,pre),F(j,10),True)/pre for j in range(-20,21)),key=lambda x:hi(x))
 Zlo=iv.mpf(str(math.nextafter(r['normalizer_lower'],-math.inf)))/pre
 # For every real L: L e^L >= L + L² + L³/2.
 num=v2+v3/2
 corrlo=(I(num)/(Zhi.b if num>=0 else Zlo.a)).a
 cv=iv.mpf(str(math.nextafter(r['CV_upper'],math.inf)))
 a=F.from_float(max(0.,float(corrlo)/float(v2)))
 # exact proposed coefficient, certified bound irrespective optimum
 res=iv.sqrt(cv*cv-2*I(a)*corrlo+I(a*a*v2))
 mu=I(m)+I(a*(c2+c4))-iv.sqrt(I(var))*res
 out.append(dict(c=float(c),mean_T=float(m),cov_TL=float(c2+c4),var_L=float(v2),normalized_DL_lower=lo(corrlo),projection=float(a),density_residual_sd_upper=hi(res),mu_T_lower=lo(mu),old_mean_lower=r['static_lower']))
print(max(out,key=lambda z:z['mu_T_lower']),flush=True)
(P/'SIGNED_T_PROJECTION.json').write_text(json.dumps(dict(scope='signed density projection static T, no acceptance or four-step claim',rows=out,best=max(out,key=lambda z:z['mu_T_lower'])),indent=2)+'\n')
