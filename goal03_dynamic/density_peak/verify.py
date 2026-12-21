"""Check the four disjoint raw sectors, then certify their union once."""
from pathlib import Path
import sys
homep=Path(__file__).resolve().parent
sys.path.insert(0,str(homep.parent/'free_mean'))
from replay import *
if __name__=='__main__':
    manifest(homep)
    if '--full' in sys.argv:
        parallel([('density_four/forward4','density_four/four'),('density_four/reverse4','density_four/verified'),
            ('density_four/joint4','density_four/joint'),('density_eight/eight','density_eight/channels'),
            ('density_eight/both','density_eight/static','--static'),('density_eight/both','density_eight/dynamic'),
            (None,'density_nine/export'),(None,'density_nine/charge'),(None,'density_nine/audit9')])
        parallel([('density_peak/join','density_peak/matrices','--kernel'),
                  ('density_peak/join','density_peak/static','--static')])
    parallel([('density_four/post',),(None,'density_eight_check/orders'),(None,'density_eight_check/terminal'),
         (None,'density_peak_check/slots'),(None,'density_peak_check/cross'),('density_peak/join','density_peak/checked')])
    check('density_peak/account')
    print('Five or more ordinary centered zero slots only. Full sign undetermined.')
