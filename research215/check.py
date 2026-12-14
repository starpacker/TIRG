from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research194/wick.py').read_text()
exec(s)
# lower derivative magnitude on all layers, g=1/50
z=F(111,112)
lo=2*F(7,8)*F(10,256)/50**4*(z*Lmin**2+YS-rt(E*R))
hi=2*F(7,8)*F(10,256)/50**4*(Lmax**2+YU+rt(E*R))
print('slope at physical drive',float(lo),float(hi))
assert lo>F('9.49') and hi<F('35.03')
