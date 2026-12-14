from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
exec((root/'research087/check.py').read_text())
v=np.load(root/'out/steady/anchor.npz')['var'][0]
assert .000747<v<.000748
s=5*(H*C+D)/(R(['.000747','.000748'])*H)
print(s)
assert s< -R(1440000)
