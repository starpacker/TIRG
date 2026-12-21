"""Reproduce all local receipts. Use --full to rebuild the kernel bins."""
from pathlib import Path
import subprocess,sys,json
here=Path(__file__).resolve().parent
assert __debug__
if __name__=='__main__':
    for name in ['baseline','bins','paired','audit']:
        if name=='bins' and '--full' not in sys.argv:continue
        got=subprocess.check_output([sys.executable,'-B','-X','utf8',str(here/(name+'.py'))])
        assert json.loads(got)==json.loads((here/(name+'.json')).read_bytes()),name
        print(name,'OK',flush=True)
