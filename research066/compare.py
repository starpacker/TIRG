from plane import *
v=np.loadtxt(here.parent/'research028/intervals.txt',encoding='utf16')
for name in ['grad','unit']:
 p=np.loadtxt(here/(name+'.csv'),delimiter=',')
 print(name,'sign mismatch',np.where(v[:,1]*p[:,-1]<0)[0])
 print('distance',np.maximum(0,np.maximum(v[:,1]-p[:,-1],p[:,-1]-v[:,2])))
 print('32 vs 48',max(abs(p[:,-1]-p[:,-2])))
 for i in range(8):
  z,b,D,c=basis(i,name)
  state=np.load(here.parent/'research065/states.npy')[i]
  x,y=statevec((b+c@D)[None],z['take'])
  assert max(abs(x[0]-state[:,0]))<1e-12
  assert max(abs(y[0]-state[:,1]))<1e-12
