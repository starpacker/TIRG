from pathlib import Path
import sys
from decimal import Decimal as D, ROUND_CEILING
here=Path(__file__).resolve().parent
from summary import U
S=str((U/3).quantize(D('1e-10'),rounding=ROUND_CEILING))
root=here.parent
exec((root/'research177/cert.py').read_text())
u=loss(S,'159e-9')
from decimal import Decimal as D
delta=str(D(str(float(u.b)+1e-12)).quantize(D('1e-8'),rounding=ROUND_CEILING))
assert u<R(delta)
print('S,delta',S,delta)
sys.path.insert(0,str(root/'research178'))
from cert import bound
bound(delta,'1.9845','4.2986',290,'.088',290)
from risk import boundrisk
boundrisk(delta)

