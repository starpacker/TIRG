"""Regenerate deterministic receipts in isolated interpreters, no output files."""
import json
from pathlib import Path
import subprocess
import sys
root=Path(__file__).resolve().parent
assert __debug__
for name in ('extend','sharp','rows','slopes'):
    data=subprocess.check_output([sys.executable,'-B','-X','utf8',str(root/(name+'.py'))])
    assert json.loads(data)==json.loads((root/(name+'.json')).read_bytes()),name
    print(name,'OK')
