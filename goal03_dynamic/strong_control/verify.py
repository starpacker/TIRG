"""Each computation runs in a fresh interpreter to isolate upstream imports."""
import json,subprocess,sys
from pathlib import Path
assert __debug__
path=Path(__file__).resolve().parent
for script,receipt in [('moments','moments'),('weighted','weighted'),('gap','gap'),('check','checked')]:
    result=json.loads(subprocess.check_output([sys.executable,'-B','-X','utf8',str(path/(script+'.py'))]))
    assert result==json.loads((path/(receipt+'.json')).read_bytes()),script
    print(script,'verified',flush=True)
