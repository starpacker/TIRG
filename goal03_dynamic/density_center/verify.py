"""Deterministic checks, separate from the original conditional signal evidence."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import *
if __name__=='__main__':
    manifest(here)
    rows=[('density_center/center','density_center/checked'),('density_center/budget','density_center/combined'),
          ('density_score_bound/bound','density_score_bound/checked'),('density_score_bound/audit',),
          (None,'density_resolve/split'),(None,'density_resolve/resolve')]
    if '--full' in sys.argv:rows.extend([(None,'density_resolve/rates'),(None,'density_resolve/marks')])
    parallel(rows)
    assert data('density_center/combined')['full_sign'] is None
    print('Four ledgers checked for the selected component only.')
