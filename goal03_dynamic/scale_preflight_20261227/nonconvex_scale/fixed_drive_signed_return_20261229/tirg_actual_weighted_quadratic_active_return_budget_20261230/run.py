import json
from signed import Q
from explore import cert
out=[]
for m,th in [('.65','.97'),('.70','.87'),('.8','.76'),('1.0','.70')]:
    top,arg,n=cert(Q('.234'),Q(m))
    assert top<Q(th)
    out.append(dict(mean_min=float(Q(m)),ratio_upper_exact=str(top),ratio_approx=float(top),certified_strict_threshold=float(Q(th)),boxes=n,worst_rectangle_diagnostic=arg))
print(json.dumps(out,indent=2))
