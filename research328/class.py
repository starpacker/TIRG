from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research327/correct.py').read_text().split('exec(src)')[0]
exec(s)
src=src.replace('def evals(x,y):',"""
typ=np.array([3-len(t) if t else -1 for t in universe])
def hit(j):
 return q[j]!=1 and obs[tuple(vec[j])]
kind=np.array([2-len(t)+int(hit(k0)) if k0!=61 else -1 for k0,t in sorted(labels)])
assert np.all(typ[inv[nz]]==kind[ix2[nz]])
print('types',np.bincount(typ+1))
def evals(x,y):""")
src=src[:src.index(' return [cost')]+"""
 return np.array([[(abs(a[typ==l])**2).sum()/2,1e-7*(abs(f[:,kind==l])**2).sum()] for l in [-1,0,1,2]])
"""+src[src.index('vals=[]'):]
src=src[:src.index('np.save(root')]+"""
np.save(root/'research328/class.npy',a)
v=(a[:,0]-a[:,1])/2
z=v[:,:,0]-v[:,:,1]
print(z)
print('rms',np.mean(z*z,0)**.5)
print('visible',np.mean(z[:,2:].sum(1)**2)**.5)
old=np.load(root/'research327/correct.npy')
target=(old[:,0]-old[:,1])/2
assert max(abs(z[:,1:].sum(1)-target[:,4]+target[:,0]-target[:,1]))<1e-10
"""
exec(src)
