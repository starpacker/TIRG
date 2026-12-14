from pathlib import Path
here=Path(__file__).resolve().parent
check112=(here.parent/'research112/check.py').read_text()
exec(check112.split('v=np.array([calc')[0])
prev=np.loadtxt(here.parent/'research137/table.txt')
for i in range(8):
 r,p,q=np.loadtxt(here/f'film{i}.txt').T
 assert abs(r[1]-r[0]-prev[i,2])<1e-9
 assert abs(logsumexp(r[:2]+p[:2])-logsumexp(r[:2]+q[:2])-prev[i,7])<1e-9
 a=np.loadtxt(here.parent/'research112'/f'film{i}.txt')[:,0]
 assert np.ptp(a-r[::2])<1e-9
exec(check112[check112.index('v=np.array([calc'):])
print('before T',prev[:,-1])

