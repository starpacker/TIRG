"""Recompute both certificates in fresh interpreters."""
from pathlib import Path
from fractions import Fraction
import json
import subprocess
import sys

assert __debug__
here = Path(__file__).resolve().parent
for name in ('row', 'bound'):
    result = subprocess.check_output([sys.executable, '-B', str(here / (name+'.py'))])
    actual = json.loads(result)
    assert actual == json.loads((here / (name+'.json')).read_bytes())
    print(name, 'ok', flush=True)
assert len(actual['rows']) == 344
assert all(Fraction(r['fixed']) <= Fraction(r['upper']) <= Fraction(r['old'])
           for r in actual['rows'])
print({k:v for k,v in actual.items() if k!='rows'})
