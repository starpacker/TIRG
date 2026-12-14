from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research103/check.py').read_text().split('def density')[0])
v=np.loadtxt(here/'table.txt')
assert v.shape==(8,8)
score=np.tanh(v[:,6]/2)
u=f*1e-5
lo=2*u*np.arctanh(u)+(2*np.arctanh(u)+2*u/(1-u*u))*(score-u)
hi=v[:,7]
assert np.min(hi-lo)>=0 and np.max(abs(v[:,6]))<28
print(np.column_stack([lo,hi,hi-lo]))
print('means',lo.mean(),hi.mean(),(hi-lo).mean())
r=np.loadtxt(here/'radial.txt')[:,:2].mean(1)
print('radial',len(r),r.min())
