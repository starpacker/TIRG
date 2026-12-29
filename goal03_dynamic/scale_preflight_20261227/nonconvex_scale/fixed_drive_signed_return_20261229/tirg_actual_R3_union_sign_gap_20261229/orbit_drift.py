"""Deterministic signed Wick orbit-averaged variance using original R3 comparison.
Requires original archived moments.py imported only for exact input contraction routine.
No physical data or trajectories.
"""
import sys,json,time
from pathlib import Path
from fractions import Fraction as F
from itertools import product,permutations
from collections import Counter
from math import prod,factorial,isqrt
import numpy as np
here=Path(__file__).resolve().parent
source=here/'upstream'/'density_history_filter'
sys.path.insert(0,str(source))
import moments as M
# signed coefficient intervals at 1e8, same safe contractions as original arrays
def signed_arrays(g,d):
 H=[];X=[];E=[]
 for f,U,V in g:
  u,x=zip(*U);v,y=zip(*V)
  x=np.array(x,dtype=np.int64);y=np.array(y,dtype=np.int64)
  assert (int(max(abs(x)))+1)*(int(max(abs(y)))+1)*f<2**62
  X.append((f*x[:,None]*y).ravel())
  E.append((f*(abs(x[:,None])+abs(y))).ravel())
  out=np.empty((len(u),len(v),d),np.uint8);a=len(u[0])
  out[:,:,:a]=np.asarray(u)[:,None,:];out[:,:,a:]=122-np.asarray(v)
  H.append(out.reshape(len(u)*len(v),d))
 X=np.concatenate(X);E=np.concatenate(E);H=np.concatenate(H);H.sort(axis=1)
 key=encode(H);ii=key.argsort();ii0=np.r_[0,np.flatnonzero(np.diff(key[ii]))+1]
 ma=int(np.diff(np.r_[ii0,len(key)]).max());scale=M.fr*M.fr//M.ff
 if ma*(int(max(abs(X)))+int(max(E)))+scale>=2**63:
  assert sum(abs(int(a))+int(b)for a,b in zip(X,E))+scale<2**63
 XX=np.add.reduceat(X[ii],ii0);EE=np.add.reduceat(E[ii],ii0)
 assert np.max(np.abs(XX))<2**62 and np.max(EE)<2**62
 lo=(XX-EE)//scale;hi=-((-XX-EE)//scale)
 return H[ii[ii0]],lo,hi

def encode(H):
 key=np.zeros(len(H),np.int64)
 for j in range(H.shape[1]):key=(key<<7)+H[:,j]
 return key

P=np.array([[M.idx[tuple(k[p[j]]*s[j]for j in range(3))] for k in M.K] for p in permutations(range(3)) for s in product((-1,1),repeat=3)],dtype=np.uint8)
assert len(P)==48

def canon(H):
 z=encode(H)
 for v in P:
  q=v[H];q.sort(axis=1);z=np.minimum(z,encode(q))
 return z

def decode(key,d):
 H=np.empty((len(key),d),np.uint8);z=key.copy()
 for j in range(d-1,-1,-1):H[:,j]=z&127;z>>=7
 return H

def group(H,lo,hi):
 keys=canon(H);ii=keys.argsort();idx=np.r_[0,np.flatnonzero(np.diff(keys[ii]))+1]
 # at most 48 distinct words per orbit. verify bound in signed int64
 assert int(np.diff(np.r_[idx,len(keys)]).max())<=48
 assert 48*max(int(np.max(np.abs(lo))),int(np.max(np.abs(hi))))<2**62
 return keys[ii[idx]],np.add.reduceat(lo[ii],idx),np.add.reduceat(hi[ii],idx)

def combine(rows,weights):
 H=np.concatenate([r[0] for r in rows]);lo=np.concatenate([w*r[1] for w,r in zip(weights,rows)]);hi=np.concatenate([w*r[2] for w,r in zip(weights,rows)])
 ii=H.argsort();idx=np.r_[0,np.flatnonzero(np.diff(H[ii]))+1]
 return H[ii[idx]],np.add.reduceat(lo[ii],idx),np.add.reduceat(hi[ii],idx)

def mass(keys,lo,hi,d):
 total=F(0)
 for start in range(0,len(keys),30000):
  H=decode(keys[start:start+30000],d)
  images=[]
  for v in P:
   q=v[H];q.sort(axis=1);images.append(encode(q))
  images=np.sort(np.stack(images,axis=0),axis=0)
  orbit=1+np.sum(images[1:]!=images[:-1],axis=0)
  mult=np.ones(len(H),np.int64);z=mult.copy()
  for j in range(1,d):
   z=1+z*(H[:,j]==H[:,j-1]);mult*=z
  x=np.maximum(np.abs(lo[start:start+30000]),np.abs(hi[start:start+30000]))
  # group exact integer weights by orbit size, Python integer sums
  for sz in np.unique(orbit):
   mask=orbit==sz
   weight=sum(int(a)*int(b)**2 for a,b in zip(mult[mask],x[mask]))
   total+=F(weight,int(sz)*M.ff**2)
 return total

def unavg(H,lo,hi):
 d=H.shape[1]; mult=np.ones(len(H),np.int64);z=mult.copy()
 for j in range(1,d):
  z=1+z*(H[:,j]==H[:,j-1]);mult*=z
 x=np.maximum(np.abs(lo),np.abs(hi));assert int(np.max(x))**2*int(np.max(mult))<2**63
 w=mult*x*x;b=min(1<<15,(2**63-1)//max(1,int(np.max(w))))
 return F(sum(int(w[i:i+b].sum())for i in range(0,len(w),b)),M.ff**2)
def main():
 t=time.time();by={}; archive=json.loads((here/'raw'/'moments.json').read_text())['1']; audits={}

 for name,k in zip('abc',[(1,0,0),(1,1,0),(1,2,0)]):
  groups=M.split(M.fibers(k,1));by[name]={}
  for d,g in sorted(groups.items()):
   if not d:continue
   H,lo,hi=signed_arrays(g,d);v=group(H,lo,hi);by[name][d]=v
   raw=unavg(H,lo,hi)
   archived=F(archive[{'a':'a','b':'d','c':'c'}[name]]['ranks'][str(d)])
   assert raw<=archived and archived-raw<F(1,10**17), (name,d,raw,archived)
   audits[name+str(d)]={'computed':str(raw),'archived_upper':str(archived)}
   print('component',name,'rank',d,'words',len(H),'orbits',len(v[0]),'sec',round(time.time()-t,1),flush=True)
 result={}
 for name,weights in [('B',[1,1,1]),('union',[1,1,2])]:
  ranks={};total=F(0)
  for d in sorted(by['a']):
   k,l,h=combine([by[x][d]for x in 'abc'],weights);s=mass(k,l,h,d)
   ranks[str(d)]=str(s);total+=s
   print(name,d,'variance_upper',float(s),'sec',round(time.time()-t,1),flush=True)
  result[name]={'rank_fractions':ranks,'variance_upper':str(total),'variance_upper_float':float(total)}
 result['unaveraged_rank_audit']=audits
 (here/'ORBIT_RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
