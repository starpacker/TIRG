from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research162/result.py').read_text().split("exec((root/'research114")[0]
exec(s.replace("exec(src)","exec(src.replace('.01786','.016990').replace('.055764','.055200'))").replace('.000040908','.000040614'))
assert loss<R('.0036662')
exec((root/'research114/risk.py').read_text().split('loss=')[0])
risk(Q('.0036662'),[96,98])
import sys
sys.path.insert(0,str(root/'research163'))
from cert import evalkl
print(evalkl(300,1682,1120,'.0036662'))
assert evalkl(300,1682,1120,'.0036662')<R('.016161')
