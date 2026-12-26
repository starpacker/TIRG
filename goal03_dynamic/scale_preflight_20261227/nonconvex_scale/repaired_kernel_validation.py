"""Fresh validation; row-local deterministic implicit kernel; frozen historical pilot CV."""
from stationary_martingale import *
import json
P=np.array(json.loads((here/'stationary_martingale.json').read_text())['coeff'])
J,N,b=run(202612270577,32,.008)
out=dict(scope='row-local deterministic implicit numerical kernel, fresh seed; coefficient frozen from historical development pilot, not trained on these rows; fixed-step only',h=.008,seed=202612270577,n=32,held=summary(J),held_cv=summary(J-N@P),coeff=P.tolist())
(here/'repaired_kernel_validation.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
