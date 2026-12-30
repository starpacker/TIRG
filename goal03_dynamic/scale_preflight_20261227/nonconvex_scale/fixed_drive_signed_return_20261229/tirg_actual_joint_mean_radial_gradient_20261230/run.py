from joint_stronger import *
import json
out=[]
for t,D in [('.234','.095'),('.20','.127'),('.175','.145'),('.15625','.160'),('.30','.021')]:
    ok,n,gap,which=cert(Q(t),Q(D))
    assert ok and gap>0,(t,D,ok,n,gap,which)
    out.append(dict(tau_min=-float(Q(t)),Lambda_lower=float(Q(D)),nodes=n,gap_exact=str(gap),gap_floor_1e6=int(gap*10**6//1)))
print(json.dumps(out,indent=2))
