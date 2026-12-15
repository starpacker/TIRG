"""Three-leg stationary diagnostics. Insert without projection losses."""
from stencil import here,root,rows
import sys
sys.path.insert(0,str(root/'goal03r6'))
from lift import block,canon,static,H,P,q,insertion,expm_multiply
import numpy as np
from itertools import combinations
B=tuple(H[v] for v in [(1,0,0),(1,1,0),(-2,-1,0)])
def run(e,table,Y):
 out=np.zeros((5,5,5,3))
 # canonicalize times by subtracting earliest
 idxs={};states={}
 for n in [1,2]:
  for ids in combinations(range(3),n):
   b=tuple(B[i] for i in ids)
   c=tuple(B[i] for i in range(3) if i not in ids)
   target=tuple(np.sum([P[i] for i in b],axis=0))
   pts,idx,A,G=block(n+e,target)
   if n==1:idxs[ids]=idx
   evaluate=insertion(pts,c,None,table)@Y.T
   for g,cols in [(0,[0]),(.02,[1,2])]:
    vec=np.zeros(len(idx));vec[idx[tuple(sorted(b))]]=1
    starts=[vec];jobs=[(0,)*n]
    if n==2:
     for l in range(2):
      later=(ids[l],)
      old=idxs[later]
      ins=insertion(list(old),(b[1-l],),idx,table).T
      for delay in [1,2,3]:
       jobs.append((delay,0) if l==0 else (0,delay))
       starts.append(ins@states[g,later,delay])
    Z=np.array(starts).T
    M=(A+g*G).T.tocsr()
    for t in range(1,5):
     keep=[i for i,k in enumerate(jobs) if t+max(k)<=4]
     Z[:,keep]=expm_multiply(.004*M,Z[:,keep])
     if n==1:states[g,ids,t]=Z[:,0].copy()
     V=Z[:,keep].T@evaluate[:,cols]
     for r,i in enumerate(keep):
      k=[0]*3
      for j,a in zip(ids,jobs[i]):k[j]=a+t
      out[tuple(k)][cols]=V[r]
 pos=lambda p:table[len(p)][canon(np.array([p]))[0]]
 T=Y[:,pos(B)]
 out[0,0,0]=T
 for t in np.ndindex(5,5,5):out[t]=out[tuple(j-min(t) for j in t)]
 flat=out.reshape(-1,3)
 print('static triad',T,flush=True)
 for name,w in rows():
  if name=='hidden':continue
  k=int(name[-1]);i=B[k]
  amp=.08*np.array([-27,36,-9])[k]
  target=amp*.004**2*(1/q[i]+Y[:,pos((i,122-i))]) if name.startswith('power') else np.full(3,2*amp*.004**3)
  target[0]=0
  print('extra',e,name,'raw',w@flat,'target',target,'diff',w@flat-target,flush=True)
 np.savez(here/f'b{e}.npz',moments=flat,triad=T)
if __name__=='__main__':
 table,Y=static()
 for e in [0,1,2]:run(e,table,Y)
