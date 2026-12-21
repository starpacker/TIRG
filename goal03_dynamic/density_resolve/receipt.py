"""Existing receipts are read-only, including with --write."""
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent

def save(name,obj):
    dest=here/name
    if '--write' in sys.argv:
        with dest.open('x',encoding='ascii') as f:
            f.write(json.dumps(obj,indent=1)+'\n')
    elif dest.is_file():
        assert json.loads(dest.read_text(encoding='ascii'))==json.loads(json.dumps(obj)),name
