"""Read-only high-rank reconstruction and the next ordinary-power ledger."""
from pathlib import Path
import sys
book=Path(__file__).resolve().parent
sys.path.insert(0,str(book.parent/'free_mean'))
from replay import *
steps=[["density_fifth/rank","density_fifth/five"],["density_fifth/audit5","density_fifth/audit"],["density_fifth/cost"],["density_fifth/six_budget"],["density_six/six","density_six/checked"],["density_six/audit6","density_six/audit"],["density_six/high_budget"],["density_top/roots","density_top/checked"],["density_top/expand","density_top/prices"],["density_top/audit"],["density_top/closure"],[None,"density_next/verify","--full"]]
if __name__=='__main__':
    manifest(book)
    if '--full' in sys.argv:
        if '--parallel' in sys.argv:parallel(steps)
        else:
            for row in steps:task(row)
    else:
        check('density_top/closure')
        audit('density_next/verify')
    table=data('density_top/closure')
    assert [table['degrees'][str(i)]['all']for i in range(1,9)]==[1,10,41,653,4716,79289,133945,1840096]
    assert table['nonconstant']==2058751
    print('Static support only. Propagated terms remain.')
