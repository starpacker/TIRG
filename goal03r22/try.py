"""Exploratory estimates only."""
from solver import *
import time
seed=int((home/'seed.txt').read_text().strip(),16)
folder=dest/('tirg22_'+str(seed)[:18])
X=np.vstack([np.load(f) for f in sorted(folder.glob('????.npy'))[:4]])
if (home/'sharp.npy').exists():S=np.load(home/'sharp.npy')[:len(X)]
else:S=np.array([X[:,28]*.43,X[:,21::3][:,:3].mean(1)*.6,.15+0*X[:,0]]).T
for t in (0,.125,.5,1,1.5,2,3,4,6,7):
 V=values(X,t,S)
 for depth in ([7,10] if not t else [9]):
    start=time.perf_counter()
    y=solve(V,1,t>6,depth)
    print(t,depth,y.mean(),y.max(),np.quantile(y,[.5,.99]),time.perf_counter()-start,flush=True)
