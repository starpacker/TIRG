from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research103/check.py').read_text().split('def density')[0])
a=np.loadtxt(here/'table.txt')
assert np.max(a[:,1])<1e-11
p=np.loadtxt(here.parent/'research139/table.txt')
s=1-2*p[:,1]
x=np.logaddexp(a[:,3],a[:,2]+a[:,5])-np.logaddexp(a[:,4],a[:,2]+a[:,6])
assert np.max(abs(s*x-a[:,7]))<1e-12
u=f*1e-5
def lower(v):
 return 2*u*np.arctanh(u)+(2*np.arctanh(u)+2*u/(1-u*u))*(np.tanh(v/2)-u)
print('before after tangent')
print(np.column_stack((p[:,-1],a[:,-1],lower(s*x))))
print('means',p[:,-1].mean(),a[:,-1].mean(),lower(s*x).mean())

