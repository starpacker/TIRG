"""Verify both independent form calculations and the budgets."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import *
def verify(full):
    manifest(here)
    parallel([('density_gauge/check','density_gauge/checked'),('density_gauge/audit',),
              ('density_gauge/check','density_gauge/initial','first'),
              (None,'density_sos/audit'),(None,'density_finite/example'),
              (None,'density_joint/obstruction'),(None,'density_joint/real_check'),
              (None,'density_vector/obstacle'),('density_tilt/check','density_tilt/checked'),
              ('density_flow/tail',),('density_tilt/directional',),('density_flow/threshold',)])
    if full:audit('density_select/verify','--full')
    a=data('density_gauge/checked')
    b=data('density_select/consequence')['refitted']
    assert F(a['I_upper'])>109>F(b['spectral']['109']['I_strict_below'])
    print('Form bound and budget verified. Cutoff 109 is insufficient on these inputs.')
if __name__=='__main__':verify('--full' in sys.argv)
