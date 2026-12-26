from active_hartree_audit import *
# Fixed physical UV and zero external source, prospective R5 mass scan.
# Predeclare broader masses including passive calibration and potentially metastable branch.
out=run2(202612270595,5,[-2.25,-4.,-6.,-8.],4,.003,6.,8.)
(here/'active_R5_matching.json').write_text(json.dumps(out,indent=2)+'\n')
