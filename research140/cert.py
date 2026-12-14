from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research110/cert.py').read_text().split('if __name__')[0]
s=s[:s.index('norm=')]+'''norm=1/iv.sqrt(2*iv.pi)
'''+s[s.index('@lru_cache'):]
exec(s.replace('norm*r**122','norm').replace('//12-Q','//10').replace('range(192)','range(-80,80)').replace('<6*Q','<5*Q'))
data=np.vstack([np.loadtxt(root/'research139/radial.txt')]+[np.loadtxt(root/f'research140/gauss{i}.txt') for i in range(8)])
assert data[:,0].min()>.00979
for i,r in enumerate(data):
 assert sum(3**j*abs(F(float(v))) for j,v in enumerate(r[2:]))<6
 v,e=integrate(r[2:])
 diff=abs(v-F(float(r[0])))
 assert diff+e<F('2e-12')
 print(i,float(v),float(e),float(diff),flush=True)
