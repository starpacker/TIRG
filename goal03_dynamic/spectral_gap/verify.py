"""Rebuild signed energy bounds and independent counting checks."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import manifest,parallel,check,data,F
assert __debug__
if __name__=='__main__':
    manifest(here)
    parallel([('spectral_gap/count','spectral_gap/counted'),
              ('spectral_gap/consequence','spectral_gap/conditional'),
              ('spectral_gap/resonance','spectral_gap/comparison'),
              ('density_layers/test','density_layers/checked'),
              (None,'density_sos/audit'),(None,'density_form/homogeneous'),(None,'density_form/verify')])
    check('spectral_gap/low','spectral_gap/checked')
    if '--full' in sys.argv:check('spectral_gap/low','spectral_gap/higher','--high')
    for name in ['checked','higher']:
        row=data('spectral_gap/'+name)
        assert row['negative_modes']==data('spectral_gap/counted')[name]['orbits']
        assert F(row['minimum_pivot'])>F(1,10) and row['upper_on_Z_alone'] is None
    print('Energy implication verified. Full density energy and stationary A sign remain open.')
