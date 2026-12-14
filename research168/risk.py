from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research167/bound.py').read_text().split("assert loss")[0]
exec(s.replace(".replace('.055764','.055200')",".replace('.055764','.055200').replace('.000322','.000120')"))
exec((root/'research114/risk.py').read_text().split('loss=')[0])
risk(1-iv.exp(-Q('.00122853')),[284,286,288,290,292])
import sys
sys.path.insert(0,str(root/'research163'))
from cert import evalkl
evalkl(321,2072,1910,'.00122853')
risk(Q('.003601'),[98,100]);evalkl(300,1682,1120,'.003601')
assert loss<R('.003600')
