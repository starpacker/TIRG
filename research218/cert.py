from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research140/cert.py').read_text()
exec(s[:s.index('data=np.vstack')])
data=np.unique(np.concatenate([np.loadtxt(root/f'research218/radial{i}.txt') for i in range(8)]),axis=0)
for i,r in enumerate(data):
 assert sum(3**j*abs(F(float(v))) for j,v in enumerate(r[2:]))<6
 v,e=integrate(r[2:])
 diff=abs(v-F(float(r[0])))
 assert diff+e<F('2e-12')
 print(i,float(v),float(e),float(diff),flush=True)
