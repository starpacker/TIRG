from report import *
d=np.load(base/'flux.npy')/2
for name,w in rows():
 z=w@d.sum(1)
 print(name,'current/2',z,'paired',z[1:]-z[0],'split',w@d[:,:,2])
