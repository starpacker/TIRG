from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research162'))
from cover import *
X=data()
assert X.shape==(12,393216)
assert X[4].max()<14.999 and X[1].max()**4<524.99 and X[7].max()<124.99 and X[10].max()<649.99
for h,t in zip([.5,.75,.95,1.4],[.226,.26,.32,.40]):
 m,s,v=compute(X,h)
 print(h,t,v.max(),(v>t).sum(),flush=True)

# certified by coordinatewise monotonicity after min caps, including qg
H=np.r_[.226,np.arange(23,61)/100]
# For each sample evaluate largest h first, retain active candidates as h decreases
ids=np.arange(X.shape[1])
radii=np.zeros(len(H))
for j in range(205,0,-1):
 h=j/100
 if j%10==5 or j==205:
  v=compute(X,h)[2]
  # retain all whose upper bound can still exceed .226 at smaller radii
  ids=np.flatnonzero(v>.2259)
  peak=max(.2259,v.max())
 else:
  peak=max(.2259,compute(X[:,ids],h)[2].max(initial=0))

 radii[(radii==0)&(H>peak+.00005)]=h
 if peak<.22591:break
print(np.c_[H,radii])
np.savetxt(Path(__file__).with_name('radii.csv'),np.c_[H,radii],fmt='%.3f')

