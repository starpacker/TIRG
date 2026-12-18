from project import *
import time
guard,fn=compilefn()
S=1<<15
data=setup(S)
for p in ((.85,1.75,4.6,.100,470,.09),(.845,1.74,4.6,.115,480,.09),(.83,1.74,4.6,.11,470,.09),(.82,1.7,4.6,.12,460,.09)):
    tic=time.time()
    z=make(fn,*p)(data)
    u=np.maximum(0.,np.minimum(z[:,3],np.max(z[:,:3],axis=1)))
    W=data[0]
    xx=W*u
    i=xx.argmax()
    print(*p,'cost',np.mean(xx)/1.273*1e6,'std', np.std(xx)/1.273*1e6/np.sqrt(S),'max',xx[i],*(round(y[i],3) for y in data),'negative',np.sum(u==0),'us', (time.time()-tic)*1e6/S,flush=True)
