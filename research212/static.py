from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research210/static.py').read_text().split('for z,c,y')[0])
u[0]=21300
v[0]=21300
tail=float(excess(v))*1e-14
assert all(i<=j for i,j in zip(u[1:],v[1:]))
D=a-b
B=b-.00037
cap=.00213**2
for l in [1e-7,1.5e-7,2e-7,3e-7]:
 r=l-D*D
 t=B*D
 gain=np.maximum(0,2*t-r)
 interior=(r>0)&(t>0)&(t<r)
 gain[interior]=t[interior]**2/r[interior]
 y=B*B+gain
 assert y.max()<cap
 val=-cap*np.expm1((np.log1p(-y/cap).sum()+np.log(.00005))/N)
 print(l,y.mean(),val,tail,val+tail)
