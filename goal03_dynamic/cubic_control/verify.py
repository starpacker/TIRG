"""Recompute deterministic certificates, ignoring any proposals."""
from pathlib import Path
import json,subprocess,sys
root=Path(__file__).resolve().parent
assert __debug__
for script,result in [('audit','audit'),('quick','first'),('gram','gram'),('necessary','necessary')]:
    doc=json.loads(subprocess.check_output([sys.executable,'-B','-X','utf8',str(root/(script+'.py'))]))
    assert doc==json.loads((root/(result+'.json')).read_bytes()),result
    print(result,'OK',flush=True)
