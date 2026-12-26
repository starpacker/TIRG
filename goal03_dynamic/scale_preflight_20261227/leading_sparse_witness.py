"""Development-only reference OU optimal sparse quartic witness design.
No new physical data or assumptions; select stationary lag patterns for later certification.
"""
import sys,json
sys.path.insert(0,'/tmp/tirg-active/goal03_dynamic/density_filter_movie')
from score import tensors,scale,camera,q,noise,rates,neg
import numpy as np
from itertools import permutations,product
from collections import defaultdict
from pathlib import Path
# Existing exact rational leading score kernel (no physical closure extrapolation).
block=tensors('A'); D=4
print('blocks',len(block),flush=True)
R={k:np.exp(-float(q[k])*.004*np.abs(np.arange(5)[:,None]-np.arange(5)[None,:]))/float(q[k])+np.eye(5)*float(noise()[rates[k]])for k in camera('A')}
def canon(W,t):return tuple(t[i] for i in sorted(range(len(W)),key=lambda i:(W[i],t[i])))
def conjugate(W,t):
 p=sorted(range(D),key=lambda i:(neg(W[i]),t[i]))
 return tuple(neg(W[i])for i in p),tuple(t[i]for i in p)
def addterm(v,W,t,w):
 t=canon(W,t);v[W,t]+=w
def feature(W,pat):
 v=defaultdict(float); shifts=5-max(pat)
 for j in range(shifts):
  t=tuple(x+j for x in pat);u=tuple(4-x for x in t)
  for ti,sgn in [(t,1),(u,-1)]:
   addterm(v,W,ti,sgn/(2*shifts));Wi,ti=conjugate(W,ti);addterm(v,Wi,ti,sgn/(2*shifts))
 return {k:w for k,w in v.items()if abs(w)>1e-14}
fs=[];desc=[]
for W in block:
 if conjugate(W,(0,0,0,0))[0]<W:continue
 seen=set()
 for t in product(range(5),repeat=D):
  t=canon(W,t)
  if min(t) or t in seen:continue
  seen.add(t);v=feature(W,t)
  if not v:continue
  fs.append(v);desc.append((W,t))
print('candidates',len(fs),flush=True)
# Build vectorized covariance in each momentum block through all 625 time tuples.
# v is distributed across conjugate blocks.
T=np.array(list(product(range(5),repeat=D)));ix={tuple(v):i for i,v in enumerate(T)}
cov=np.zeros((len(fs),len(fs)));mean=np.zeros(len(fs))
for W,(a,b,m)in block.items():
 NW=tuple(sorted(map(neg,W)))
 V=np.zeros((625,len(fs)));U=np.zeros_like(V)
 for k,f in enumerate(fs):
  for (w,t),z in f.items():
   if w==W:V[ix[t],k]+=z
   if w==NW:U[ix[t],k]+=z
 Tscore=np.array([(float(x+y)/scale**6)for x,y in zip(a.flat,b.flat)])
 mean+=V.T@Tscore
 K=np.zeros((625,625));perms=[p for p in permutations(range(D))if all(W[i]==neg(NW[p[i]])for i in range(D))]
 for p in perms:
  Q=np.ones_like(K)
  for i in range(D):Q*=R[W[i]][T[:,i,None],T[None,:,p[i]]]
  K+=Q
 cov+=V.T@K@U
cov=(cov+cov.T)/2
keep=np.diag(cov)>1e-18
orig=np.where(keep)[0];cov=cov[np.ix_(keep,keep)];mean=mean[keep];desc=[desc[i]for i in orig]
# reference KL norm: ||L||²/2. For selected witnesses E(L O)=mean, contribution=mean^T Cov^-1 mean/2
ref=float(json.load(open('/tmp/tirg-active/goal03_dynamic/density_filter_movie/checked.json'))['A']['four_JS_and_KL'][0])
# verify known witness contribution matches exact historical overlap
a,d,c=camera('A')[:3];W=tuple(sorted((a,d,d,c))); pat=tuple((0,0,0,1)[i]for i in sorted(range(4),key=lambda i:(a,d,d,c)[i]))
known=next(i for i,v in enumerate(desc)if v==(W,pat) or v==(conjugate(W,pat)))
print('known',desc[known],mean[known],cov[known,known],mean[known]**2/(2*cov[known,known]),flush=True)
# Greedy regression with covariance pivot criterion, force known witness into set.
def greedy(name,allowed):
 sel=[known];rows=[]
 for count in range(1,21):
  G=cov[np.ix_(sel,sel)];v=mean[sel];alpha=np.linalg.solve(G,v);energy=v@alpha/2
  rows.append(dict(n=count,contribution=float(energy),fraction=float(energy/ref),witnesses=[{'modes':desc[i][0],'time_pattern':desc[i][1],'weight':float(w),'lead_mean':float(mean[i]/2),'OU_variance':float(cov[i,i])}for i,w in zip(sel,alpha)]))
  if count in (1,2,3,4,5,6,8,10,15,20):print(name,count,float(energy/ref),desc[sel[-1]],flush=True)
  x=cov[:,sel];z=np.linalg.solve(G,x.T);diag=np.diag(cov)-np.sum(x*z.T,axis=1);res=mean-x@alpha
  ratio=np.where((diag>1e-13*max(np.diag(cov)))&allowed,res*res/np.maximum(diag,1e-40),-1.);ratio[sel]=-1
  idxbest=int(np.argmax(ratio))
  if ratio[idxbest]<=0:break
  sel.append(idxbest)
 return rows
allrows=greedy('all',np.ones(len(desc),bool))
tworows=greedy('two_times',np.array([len(set(t))<=2 for W,t in desc]))
adjrows=greedy('adjacent',np.array([max(t)<=1 for W,t in desc]))
out=dict(scope="OU reference design only; exact preexisting score tensor, floating regression, true moments not certified",reference_KL=ref,allrows=allrows,tworows=tworows,adjrows=adjrows)
Path('leading_sparse_witness.json').write_text(json.dumps(out,indent=2)+'\n')
