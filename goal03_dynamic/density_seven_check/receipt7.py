"""Keep the rank-seven receipts beside this directory's audit code."""
from pathlib import Path
import json,sys
def compare(data,name):
    path=Path(__file__).resolve().parent/name
    if '--store' in sys.argv:
        with path.open('x',encoding='utf8')as f:
            json.dump(data,f,indent=1)
            f.write('\n')
    else:assert json.loads(path.read_bytes())==data
    print(json.dumps(data,indent=1))
