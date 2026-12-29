"""Exact integer lattice geometry only; no physical observations."""
import numpy as np
from math import pi,sqrt
from itertools import product
import json
A=(1,0,0); b=(1,1,0); c=(1,2,0); C=(2,1,0); e=(0,1,0); d=(2,3,0)
neg=lambda a:tuple(-x for x in a)
add=lambda a,b:tuple(x+y for x,y in zip(a,b))
sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
norm=lambda a:sqrt(sum(x*x for x in a))
pairs={'A_b_c':(b,c),'A_b_minus_c':(b,neg(c)),'B_minus_c_a':(neg(C),A),'B_minus_c_b':(neg(C),b),'e_d':(e,d),'cumulative_b_bplusc':(b,add(b,c))}
polys={'A_adjacent':[(0,0,0),A,add(A,c),b],
       'A_interleaved':[(0,0,0),A,sub(A,b),b]}
def planehull(points):
 pts=sorted(set((p[0],p[1]) for p in points))
 cross=lambda a,b,c:(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
 lo=[]
 for p in pts:
  while len(lo)>1 and cross(lo[-2],lo[-1],p)<=0:lo.pop()
  lo.append(p)
 hi=[]
 for p in pts[::-1]:
  while len(hi)>1 and cross(hi[-2],hi[-1],p)<=0:hi.pop()
  hi.append(p)
 return lo[:-1]+hi[:-1]
def perim(points):
 H=planehull(points);return sum(sqrt(sum((a-b)**2 for a,b in zip(p,q))) for p,q in zip(H,H[1:]+H[:1]))
out={'pair_surface':{name:{'union':pi*(norm(j)+norm(k)+norm(sub(j,k)))/2,'overlap':pi*(norm(j)+norm(k)-norm(sub(j,k)))/2}for name,(j,k) in pairs.items()},
 'polygon_surface':{name:pi*perim(S)/2 for name,S in polys.items()},'exact_counts':{}}
for R in [16,32,64]:
 axis=np.arange(-R,R+1,dtype=np.int64)
 x,y,z=np.meshgrid(axis,axis,axis,indexing='ij',sparse=True)
 rr=x*x+y*y+z*z<=R*R
 X,Y,Z=np.where(rr)
 pts=np.stack([axis[X],axis[Y],axis[Z]],axis=1)
 masks={}
 for p0 in set(p for pair in pairs.values()for p in pair)|set(p for S in polys.values() for p in S):
  v=pts-np.array(p0,dtype=np.int64)
  masks[p0]=np.sum(v*v,axis=1)>R*R
 rows={}
 for name,(j,k) in pairs.items():
  a,b=masks[j],masks[k];u=int(np.count_nonzero(a|b));o=int(np.count_nonzero(a&b))
  assert u+o==int(np.count_nonzero(a))+int(np.count_nonzero(b))
  rows[name]={'union':u,'overlap':o,'union_over_R2':u/R**2,'overlap_over_R2':o/R**2}
 for name,S in polys.items():
  loss=np.logical_or.reduce([masks[p] for p in S]);v=int(np.count_nonzero(loss));rows[name]={'union':v,'union_over_R2':v/R**2}
 out['exact_counts'][R]=rows
print(json.dumps(out,indent=2))
