"""Harris-compatible maximal coupling with independent discrete-invariant replicates."""
from nonconvex_coupling import *
out=[]
for seed,h in [(202612270567,.008),(202612270568,.004)]:
    out.append(run(seed,16,-1.25,h,False,8.,1.))
    (here/'invariant_refine.json').write_text(json.dumps(out,indent=2)+'\n')
