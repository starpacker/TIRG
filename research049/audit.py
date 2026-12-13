from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
for it,filename,script in [(36,'wick','wick'),(37,'residual','residual'),(40,'direction','run')]:
 target=here.parent/('research%03d'%it)/(script+'.py')
 ns={'__file__':str(target)}
 exec(target.read_text().rsplit('\nexec(source)',1)[0],ns)
 src=ns['source'].replace('if n%2==0:', 'if C.shape[-1]%2==0:')
 assert 'if C.shape[-1]%2==0:' in src
 src=src.split('np.savetxt')[0]
 exec(src,ns)
 p=np.array(ns['rows'])
 q=np.loadtxt(target.parent/(filename+'.csv'),delimiter=',')
 print('verified',it,ns['C'].shape,np.max(abs(p-q),axis=0),flush=True)
 assert np.max(abs(p-q))<1e-13
 np.savetxt(here/(filename+'14.csv'),p,delimiter=',')
