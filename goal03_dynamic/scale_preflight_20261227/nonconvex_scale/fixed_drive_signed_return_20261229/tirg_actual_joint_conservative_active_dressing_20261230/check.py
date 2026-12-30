from fractions import Fraction as F
import json
from conservative import cert,Q
betas=[Q(str(x)) for x in [.4,.45,.5,.55,.6,.65,.7,.8,1.]]
results=cert(Q('.234'),Q('.095'),betas)
assert results==json.load(open('CONSERVATIVE.json'))
thresholds={.55:".00864",.6:".01971",.65:".02880",.7:".03632",.8:".04791"}
for row in results:
    if row["beta"] in thresholds:
        assert F(row["exact"])>F(thresholds[row["beta"]])
print("exact coupled conservative margins verified")
