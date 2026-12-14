from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research221/cells.py').read_text()
s=s[:s.index('def group')]+'''
def group(t):
 a=[t.copy()]
 for j in np.where(~t)[0][::-1]:
  y=a[-1].copy()
  y[j]=True
  a.append(y)
 return np.stack(a)
'''+s[s.index('def score'):]
s=s.replace("f'cell{idx}.npz'","f'chain{idx}.npz'").replace('assert np.isfinite(r[0])','assert np.isfinite(r).all()')
exec(s)
