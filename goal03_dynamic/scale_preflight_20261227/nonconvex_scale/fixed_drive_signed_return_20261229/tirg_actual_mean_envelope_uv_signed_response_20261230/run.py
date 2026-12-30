import json
from signed import Q
from mean_bound import cert as pos
from mean_negative import cert as neg
out=[]
for t,lo,hi in [('.234','.8','1.775'),('.20','.7','1.64'),('.175','.5','1.55'),('.15625','.4','1.48')]:
  p,n=pos(Q(t),Q(hi)),neg(Q(t),Q(lo))
  assert p[0] and n[0] and p[2]>0 and n[2]>0
  out.append(dict(tau_min=-float(Q(t)),mean_strict_lower=-float(Q(lo)),mean_strict_upper=float(Q(hi)),nodes_lower=n[1],nodes_upper=p[1],lower_gap_exact=str(n[2]),upper_gap_exact=str(p[2]),lower_gap_floor_1e6=int(n[2]*10**6//1),upper_gap_floor_1e6=int(p[2]*10**6//1)))
print(json.dumps(out,indent=2))
