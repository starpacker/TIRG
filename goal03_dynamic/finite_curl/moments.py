"""Low powers of the terminal-free drift, in the common free_mean coupling."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from inputs import install,raw
sys.path.insert(0,str(here.parent/'joint_forces'))
import force_propose as z
assert __debug__
install.angular_module(z.D)
names=['2'+k+'0' for k in ('ad','ac','da','dc','dd')]+['3'+k+'0' for k in ('ad','ac','da','dc','dd','ca','cd')]
if __name__=='__main__':
    if '--propose' in sys.argv:
        out={k:z.solve(k,steps=16) for k in names}
    else:
        anchors=raw('finite_curl/anchors')
        assert set(anchors)==set(names)
        out={k:z.check(k,anchors[k],full='--full' in sys.argv) for k in names}
    print(json.dumps(out,separators=(',',':')))
