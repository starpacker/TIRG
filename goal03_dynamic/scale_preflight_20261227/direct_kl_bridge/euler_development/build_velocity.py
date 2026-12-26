"""Ordered exact kernel source U and low (ranks<=2) P+S, rounded to float for diagnostic only."""
import os,sys,ctypes as ct,json,struct,subprocess
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'visible_stein_third'))
from conditional_lift import *
here=Path(__file__).resolve().parent
rows=[]
v0=np.zeros(123);v1=np.zeros(123)
for k in fh.vectors:
  for H in [(),(k,)]:
    if total(H)!=k:continue
    W=canonical(tuple(sorted(H+(fh.neg(k),))))
    p=fh.P(k,H)+S[W]
    if H:v1[fh.index[k]]=float(p)
    else:v0[fh.index[k]]=float(p)
  for i,j in hd.pairs(k):
    u=(q[i]*hd.h(i,k)+q[j]*hd.h(j,k))/2
    W=canonical(tuple(sorted((i,j,fh.neg(k)))))
    p=fh.P(k,(i,j))+S[W]
    rows.append((fh.index[k],fh.index[i],fh.index[j],float(u),float(p)))
assert len(rows)==7009
dtype=np.dtype([('k','i4'),('i','i4'),('j','i4'),('pad','i4'),('u','f8'),('p','f8')],align=True)
arr=np.empty(len(rows),dtype=dtype)
for h,a in enumerate(rows):arr[h]=(a[0],a[1],a[2],0,a[3],a[4])
assert arr.dtype.itemsize==32
np.savez(here/'velocity.npz',rows=arr,linear=v1,base=v0,q=np.array([float(q[k])for k in fh.vectors]),keys=np.array(fh.vectors))
subprocess.run(['cc','-O3','-fPIC','-shared',str(here/'velocity.c'),'-o',str(here/'velocity.so')],check=True)
print('ordered pair rows',len(rows),'scalar/linear nonzero',np.count_nonzero(v0),np.count_nonzero(v1))
