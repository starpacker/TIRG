from fractions import Fraction as F
import json
a2=F('.0972');s=F('.24');t=F('.234')
rows=[]
assert 9-6*a2/s>0 and 1-4*s>0
for beta,cap in [('.19','.003'),('.2','.029'),('.25','.178'),('.3','.35'),('.55','1.80'),('.6','2.20'),('.8','3.9'),('1','6.9')]:
 b=F(beta);k=9*b*b-t-6*a2/s*b*b*(1-s*b*b)
 rows.append(dict(beta=beta,margin_exact=str(k),margin=float(k)))
 assert k>0
print(json.dumps(rows,indent=2))
