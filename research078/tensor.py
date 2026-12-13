from pathlib import Path
import numpy as np,runpy
root=Path(__file__).resolve().parents[1]
# real basis with one representative per Fourier pair
from itertools import product
ks=np.array([k for k in product(range(-3,4),repeat=3) if sum(i*i for i in k)<=9 and k>(0,0,0)])
grid=np.indices((13,)*3).reshape(3,-1)/13
arg=2*np.pi*ks@grid
B=np.vstack([np.ones(arg.shape[1]),np.sqrt(2)*np.cos(arg),np.sqrt(2)*np.sin(arg)])
l=9*(ks**2).sum(1)
Q=np.r_[1,1+l,1+l]
assert B.shape[0]==123
assert np.max(abs(B@B.T/B.shape[1]-np.eye(123)))<1e-12
D=[np.vstack([np.zeros(arg.shape[1]),-3*k[:,None]*B[62:],3*k[:,None]*B[1:62]]) for k in ks.T]
for j in [1,2,3]:
 x=np.cos(np.arange(123)*j)/np.sqrt(Q)
 field=x@B
 def proj(z):return B@z/B.shape[1]
 G=Q*x+proj(field**3)/6
 J=np.diag(Q)+(B*field**2)@B.T/(2*B.shape[1])
 trace=(B*B).sum(0)
 wick=proj(field*trace)-J@G
 assert abs(wick-123*x+J@G).max()<1e-10
 df=2*proj(sum((d*d).sum(0) for d in D))
 assert abs(df[0]-12744)<1e-8 and abs(df[1:]).max()<1e-8
 grad=sum((x@d)**2 for d in D)
 F=proj(grad)
 DB=-J+.04*B@sum((x@d)*d for d in D).T/B.shape[1]
 b=-G+.02*F
 drift=(wick-DB@b+proj(field*trace)-.02*df)/2
 print(j,np.linalg.norm(wick),drift[0],np.linalg.norm(drift),np.linalg.norm(DB-DB.T))
