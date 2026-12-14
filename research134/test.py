from layout import *
import sys
C=int(sys.argv[1]); Z=np.load(here/('candidate%d.npz'%C))['Z']
b=np.load(here/'index.npz')
key,m,unit,f,r,w=b['data'].T
i=0;worst=999
for n in b['dims']:
 A=(Z*m)[i:i+n*n].reshape(n,n)
 print(n,np.abs(A-A.T).max(),np.linalg.eigvalsh(A/1e7)[0]) if np.linalg.eigvalsh(A/1e7)[0]<.0001 else None
 worst=min(worst,np.linalg.eigvalsh(A/1e7)[0])
 i+=n*n
print('worst',worst)
