from pathlib import Path
root=Path(__file__).resolve().parents[1]
code=(root/'research256/check.py').read_text()
code=code.replace("products=[]",'''
s=s.replace(" count+=len(i)", """ n=load(283)
 assert np.array_equal(n['rows'],i)
 assert np.all(n['vals']<=d['vals']+1e-11)
 gain[i]=np.maximum(gain[i],v[i]-(1/.403)*value(n['vals']))
 count+=len(i)""")
products=[]''')
exec(code)

