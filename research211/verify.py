from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research204/verify.py').read_text()
s=s.replace(' d=load(204)',""" w=load(199)
 jx=w['rows']
 assert np.array_equal(jx,np.flatnonzero(r<s))
 v[jx]=np.minimum(v[jx],2.4*value(w['vals']))
 d=load(204)""").split('assert count==')[0]
exec(s)
assert count==10420
