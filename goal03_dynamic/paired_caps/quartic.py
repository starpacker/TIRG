"""Rebuild the fourth moments without a terminal weight for the B martingale formula."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from inputs import raw,install
sys.path.insert(0,str(here.parent/'joint_forces'))
import force_propose as y
assert __debug__
install.angular_module(y.D)
labels=['4'+i+'0' for i in 'adc']
if __name__=='__main__':
    if '--propose' in sys.argv:out={k:y.solve(k) for k in labels}
    else:out={k:y.check(k,a) for k,a in raw('paired_caps/anchors').items()}
    print(json.dumps(out,indent=1))
