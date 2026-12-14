from mpmath import iv
from pathlib import Path
iv.dps=40
R=iv.mpf
lam=R('.036')
L=iv.log(1+1/lam)
assert 2*L<7
for z,r in [(R('.684'),R(31)/32),(R('.587'),R(4)/5)]:
    v=z*L*(1+(2*(1+lam)*L)**(-r))
    print(v)
    assert v<R(8)/3
root=Path(__file__).resolve().parents[1]
s=(root/'research095/test.py').read_text().replace('.167','.036').replace('.00675','.00598').replace('.006715','.005960').replace('.000061065','.000061077').replace('48,50,52,54,56','56,58,60,62').replace('risk(52)','risk(58)')
exec(s.replace('F(4,3)/','F(23,10)/'))
