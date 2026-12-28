"""Numerical (non-certifying) partition scan; no physical data."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).parent.parent/'fn_field_R5_density'))
from nested_BL import *
import numpy as np
from scipy.signal import fftconvolve
from collections import Counter
from itertools import combinations
R=float(r);U=float(u)/12;a=2.9078145815721927;Z=1414.740410065675
ks=sorted(set(K)-{0},reverse=True);cnt=Counter(K)
dx=.005;x=np.arange(-40,40+dx/2,dx)
def rough(c,groups):
 A=(a+c-2*R)/2;G=A*A/(4*U);v=A*x*x-U*x**4-G
 for ks0 in groups:
  s=[1/(k+c)for k in ks0];m=sum(cnt[k]*z for k,z in zip(ks0,s));lam=max(s)/m
  g=np.exp(-x*x/(2*m))/np.sqrt(2*np.pi*m)*dx
  w=fftconvolve(np.exp(lam*v),g,'same');v=np.log(np.clip(w,1e-300,1))/lam
 z=np.sum(np.exp(v-c*x*x/2))*dx*np.sqrt(c/(2*np.pi))
 return np.exp((.5*sum(np.log((k+a)/(k+c))for k in K)+G+np.log(z))/2-np.log(Z))
def partition(cuts):
 prev=10**9;out=[]
 for cut in cuts:
  q=tuple(k for k in ks if cut<k<=prev);prev=cut
  if q:out.append(q)
 return tuple(out)
def cuts(groups):
 return [max(g0)for g0 in groups[1:]]+[0]
if __name__=='__main__':
 groups=partition([81,45,27,18,9,0]);allg=tuple((k,)for k in ks)
 rows=[]
 for c in [.6,1.,1.4,1.8,2.2,2.6,3.0]:
  for name,g in [('default',groups),('all_desc',allg),('all_asc',allg[::-1]),('default_asc',groups[::-1]),('one',(tuple(ks),))]:
   z=rough(c,g);rows.append((z,c,name,g));print(z,c,name,flush=True)
 best=min(rows,key=lambda t:t[0]);print('BEST INITIAL',best,flush=True)
 # greedy split/merge and small c scan of fixed non-physics shell groupings.
 c0=best[1];g0=best[3]
 for j in range(7):
  opts=[]
  for i,g in enumerate(g0):
   for k in range(1,len(g)):
    opts.append(g0[:i]+(g[:k],g[k:])+g0[i+1:])
  for i in range(len(g0)-1):opts.append(g0[:i]+(g0[i]+g0[i+1],)+g0[i+2:])
  for i in range(len(g0)-1):opts.append(g0[:i]+(g0[i+1],g0[i])+g0[i+2:])
  r=[(rough(c0,g),g)for g in opts];z,g=min(r,key=lambda t:t[0])
  if z>=best[0]-1e-6:break
  g0=g;best=(z,c0,'greedy',g0);print('STEP',j,best,flush=True)
 print('BEST',best,flush=True)
 for c in [c0-.3,c0-.2,c0-.1,c0+.1,c0+.2,c0+.3]:
  if c>0:
   z=rough(c,g0);print('MASS',z,c,flush=True)
