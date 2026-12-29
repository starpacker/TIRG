from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json,hashlib,contextlib,io
root=Path(__file__).resolve().parent
pa=root/'agent3_score.py'
e={'__file__':str(pa)}
exec(pa.read_text().split('M=10')[0],e)
moments=e['moments'];rootup=e['rootup'];rho=e['rho'];dot=e['dot'];modes=e['modes'];Counter=e['Counter']
orbits=Counter(tuple(sorted(map(abs,k)))for k in modes)
M=6
table={k:moments(k,M)for k in orbits}
def Vnorm(m):
 ans=sum(rootup(rho*table[k][m],m)*F(c,dot(k,k)+2+9*sum(k))for k,c in orbits.items())
 return rootup(ans,2)
lr=root.parent/'tirg_actual_score_weighted_residual/LEDGER_SHIFT.json'
L=json.loads(lr.read_text())
# each recorded float derived by exact rational->nearest IEEE binary64; outward decimal
# 1e-10 exceeds conversion and printed precision at reported scales (<10).
ranks=[sum(F(str(v['gauss_norm_sq'][j]))*v['count']+F(v['count'],10**10)for v in L['by_orbit'].values())for j in range(3)]
# Residual R0 has negative sign by direct d>0,c(k,0)<=0; alpha is positive.
alpha=F(L['shift_exact']);const= max(abs(rootup(ranks[0],2)-alpha),abs(F(0)-alpha))
# conservative const via |R0| lower bound, exact serialized interval +-1e-10
lo0=max(0,ranks[0]-2*F(sum(v['count']for v in L['by_orbit'].values()),10**10))
# rootup(l,2) minus resolution is lower
clo=rootup(lo0,2)-F(1,10**7)
const=max(abs(rootup(ranks[0],2)-alpha),abs(clo-alpha))
R4=rootup(rho,4)*(const+rootup(F(15),4)*rootup(ranks[1],2)+rootup(F(639),4)*rootup(ranks[2],2))
E2=F('2.256');E4=rootup(R4**2+rootup(R4**4+E2**4,2),2)
caps={}
for m in range(2,M+1):
 U=rootup(E2**(m-2)*E4**2,m);caps[m]=U*Vnorm(m)
err=min(caps.values());vtrial=F(json.loads((root/'NU_TRIAL_PRODUCT.json').read_text())['exact_cap']);total=vtrial+err
out={'scope':'true actual shifted physical second density L2 upper via exact weighted trial product and score error L4', 'R4_upper':float(R4),'score_error_L2':float(E2),'score_error_L4_upper':float(E4),'trial_source_norm_upper':float(vtrial),'error_source_norm_caps':{m:float(v)for m,v in caps.items()},'weighted_V_norms':{m:float(Vnorm(m))for m in caps},'total_nu_upper':float(total),'exact_total':str(total),'target_N_sd_gamma_for_old_budget_relative':float(F(2246,1)*F('.00005')/total),'source_sha256':{str(p.name):hashlib.sha256(p.read_bytes()).hexdigest()for p in [pa,lr,root/'NU_TRIAL_PRODUCT.json']}}
print(json.dumps(out,indent=2))
