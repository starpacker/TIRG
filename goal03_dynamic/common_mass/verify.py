"""Fresh processes protect the original Wick-coefficient caches."""
from pathlib import Path
import json,sys,subprocess
here=Path(__file__).resolve().parent
assert __debug__
for tag in ('gauss','mark','early'):
    data=subprocess.check_output([sys.executable,'-B',str(here/'check.py'),tag])
    assert json.loads(data)==json.loads((here/(tag+'.json')).read_bytes())
    print(tag,'ok',flush=True)
