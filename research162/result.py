from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research130/check.py').read_text().replace('.000061049','.000040908').replace("R('28e-9')","R('88e-9')")
exec(src)
assert loss<R('.003763')
exec((root/'research114/risk.py').read_text().split('loss=')[0])
risk(Q('.003763'),[90,92,94,96])
import sys
sys.path.insert(0,str(root/'research163'))
from cert import evalkl
print(evalkl(300,1682,1120,'.003763'))
