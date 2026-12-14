from analyze import *
raw=np.array([float(line.split('[')[1].split(',')[0]) for line in open(here/'bounds.txt')])
grid=[]
for i in range(8):
 t,w,r,p,q=np.loadtxt(here.parent/f'research146/grid{i}.txt')[1:,:5].T
 grid.append(logsumexp(r+p,b=w)-logsumexp(r+q,b=w))
a=np.array([film(i) for i in range(8)])
print('max grid change',np.max(abs(raw-grid)))
print('max holdout change',np.max(abs(raw-a[:,0,0])))
print('max recompute change',np.max(abs(raw-a[:,1,0])))
print('max residual',a[:,:,4].max())
print('mean central',np.mean(raw*np.tanh(raw/2)))
