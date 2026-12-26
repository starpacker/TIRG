from active_hartree_audit import *
out=run2(202612270596,5,[-1.,0.,1.5,3.],4,.002,6.,8.)
(here/'active_R5_upper_mass.json').write_text(json.dumps(out,indent=2)+'\n')
