"""Only the original 051 development centers. No 053 rows."""
from majorant import *
import time
src=base/'research162/state.py'
g={'__file__':str(src)}
exec(src.read_text().split('for j in range(96):')[0],g)
g['params']['workers']=1
def describe(mat,label):
    print(label)
    print(np.round(np.quantile(mat,[0,.5,.95,.99,1],axis=1).T,8))
Z=np.load(base/'research051/dev.npy')
p=np.loadtxt(base/'research051/quick.csv',delimiter=',')[:,-1]+1e-8
X=g['vals'](Z).T
start=time.time()
S=np.hstack([stats(z)[0] for z in np.split(Z,4)])
print('seconds per 512',time.time()-start)
w=np.exp(.1375*np.minimum(0,X[0]**2-11.25))
data=enclosure(X,S,0,debug=True)
describe(np.vstack((data,data[-1]*w/(8*p))),'L,GT,MQ,mu,M,t,H,T,qT/s0')
for h in (0,.1,.2,.3,.4,.5,.65,.75,1,1.25,1.5,2,2.5,3):
    print(h,np.quantile(enclosure(X,S,h),[0,.5,.9,1]))

