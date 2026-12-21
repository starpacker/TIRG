"""Rebuild the common-control obstruction and the high-to-low transfer."""
from pathlib import Path
import sys
root19=Path(__file__).resolve().parent
sys.path.insert(0,str(root19.parent/'free_mean'))
from replay import *
if __name__=='__main__':
    manifest(root19)
    parallel([('density_common/centers',),('density_common/center_review','density_common/review'),
              ('density_common/support',),('density_common/lower',),('density_drop/summarize','density_drop/summary'),
              ('density_drop/reverse5','density_drop/check'),(None,'density_drop_add/verify')])
    if '--full' in sys.argv:parallel([(None,'density_drop/drop'),(None,'density_mark/verify','--full')])
    print('Static centers and a floating history pilot. No sign for the camera.')
