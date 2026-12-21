"""Verify every local receipt, with independent checks on both static prices."""
from pathlib import Path
import subprocess,sys,json,runpy
assert __debug__
here=Path(__file__).resolve().parent
def check(target,script,*args):
    saved=json.loads((here/(target+'.json')).read_bytes())
    raw=subprocess.check_output([sys.executable,'-B','-X','utf8',str(here/(script+'.py')),*args])
    assert saved==json.loads(raw),target
    if script=='static':
        audit=runpy.run_path(str(here.parent/'strong_control_review/verify.py'))
        assert audit['static'](saved['certificate'])==saved['certificate']['upper']
    print(target,'OK',flush=True)
if __name__=='__main__':
    if '--full' in sys.argv:
        check('static','static')
        check('combined','static','82','.122','2')
    check('prices','prices')
    check('solved','solve')
