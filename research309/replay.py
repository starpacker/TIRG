from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research306/check.py').read_text()
base=(root/'research305/check.py').read_text().split('for n in range')[0]
exec(base)
exec(src[src.index('table.update'):src.index('L=R(8)')])
table={k:r*(1+R('1e-25')) for k,r in table.items()}
assert all(0<r<1 for r in table.values())
exec(src[src.index('L=R(8)'):])
