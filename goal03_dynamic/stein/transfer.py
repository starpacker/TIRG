"""For one new static coupling. No legacy displacement prices may enter these rows."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein_diss'))
from price import one

def run():
    assert __debug__
    src=json.loads((here/'signed.json').read_bytes())['bounds']
    data={}
    for p in range(2,15,2):
        r=src[str(p)]
        data[p]=one(p,r['HS'],r['op'])
    return data

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
