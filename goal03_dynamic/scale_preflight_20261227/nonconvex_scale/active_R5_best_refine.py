from active_hartree_audit import *
# One independent refinement at previously frozen best scan mass, not selected on this seed.
out=run2(202612270597,5,[-1.],12,.001,8.,12.)
(here/'active_R5_best_refine.json').write_text(json.dumps(out,indent=2)+'\n')
