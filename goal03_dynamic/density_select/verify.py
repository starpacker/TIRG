"""Verify a single certificate by default. --full also rechecks both earlier stages."""
from pathlib import Path
import subprocess,sys,json
here=Path(__file__).resolve().parent
if __name__=='__main__':
    assert __debug__
    stages=[('refit','refitted'),('consequence','consequence')]
    if '--full' in sys.argv:stages=[('check','checked'),('extend','extended')]+stages
    for script,receipt in stages:
        actual=subprocess.check_output([sys.executable,'-B','-X','utf8',str(here/(script+'.py'))])
        assert json.loads(actual)==json.loads((here/(receipt+'.json')).read_bytes()),script
        print(receipt,'matches',flush=True)
