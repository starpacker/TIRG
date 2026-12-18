"""Independent subprocess checks for the time-resolved calculation, no new physical data."""
from replay_corrected import run,checks,ThreadPoolExecutor
import sys
extra=[
    'timeblock/static','timeblock/calibrate','timeblock/storage --test','timeblock/bridge --test',
    'timeblock/spectral --test','weakdual/linecheck',
    'orthogonal/check','orthogonal/hs_check','orthogonal/contractions',
    'orthogonal/stop/check','orthogonal/capacity/check',
    'gate_lift/martingale/flow','gate_lift/martingale/calibrations',
    'gate_soft/certificate','gate_soft/validation','gate_soft/review','gate_soft/test_product',
    'weakdual/channel/envelope','weakdual/channel/channel_credit','weakdual/channel/fast',
    'weakdual/conjugate/check_math','weakdual/conjugate/support','weakdual/conjugate/support_bound',
    'weakdual/excess/reprice','weakdual/focus/paired_price','bundle/check']
def validate():
    assert __debug__
    with ThreadPoolExecutor(2) as pool:
        for _ in pool.map(run,extra):pass
    print('Verified independent stages',len(extra))
if __name__=='__main__':
    assert sys.argv[1:] in ([],['--all'])
    if len(sys.argv)>1:checks()
    validate()
