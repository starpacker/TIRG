from stress import *
from direction_paired_field import capture
import hashlib
paths,ys,v=capture(.02,8)
a=np.load("steady/anchor.npz")
for key,raw in [('films',np.concatenate([p[3] for p in paths])),('y',np.concatenate(ys)),('var',v),('stats',np.vstack([np.array(p[4]).T for p in paths]))]:
 d=abs(raw-a[key]);print(key,hashlib.sha256(raw.tobytes()).hexdigest(),d.max(),np.count_nonzero(d))
 assert np.array_equal(raw,a[key])
print('max residual noise difference',abs((a['y']-a['films'])-(np.concatenate(ys)-np.concatenate([p[3] for p in paths]))).max())
