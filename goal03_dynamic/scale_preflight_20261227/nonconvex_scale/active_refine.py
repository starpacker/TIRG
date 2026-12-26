from active_hartree_audit import *
out=run2(202612270564,4,[-1.75,-1.25],4,.002,6.,8.)
(here/'active_refine.json').write_text(json.dumps(out,indent=2)+'\n')
