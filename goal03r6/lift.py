"""Nested degree budgets and joint OU history correction."""
from pathlib import Path
import sys
here6=Path(__file__).resolve().parent
sys.path.insert(0,str(here6.parent/'goal03r5'))
from interacting import *
from edge import add
from filtering import kron,basis
from collections import Counter
legs=tuple(H[tuple(a)] for a in camera)
def contract(rows,other,Y,lookup):
 # <W_rows W_other> up to degree six, separated into all possible cross pairings
 n=rows.shape[1];u=len(other);out=np.zeros((len(rows),3))
 for count in range(max(0,(n+u-5)//2),min(n,u)+1):
  for jj in it.combinations(range(u),count):
   fac=1/math.prod(q[other[j]] for j in jj)
   for ii in it.permutations(range(n),count):
    sel=np.arange(len(rows))
    for i,j in zip(ii,jj):
     sel=sel[rows[sel,i]==122-other[j]]
     if not len(sel):break
    if not len(sel):continue
    a=rows[sel][:,[i for i in range(n) if i not in ii]]
    b=np.broadcast_to([other[j] for j in range(u) if j not in jj],(len(a),u-count)).astype(int)
    code=canon(np.column_stack((a,b)))
    lut,indices=lookup[n+u-2*count]
    pos=np.searchsorted(lut,code)
    assert np.array_equal(lut[pos],code)
    out[sel]+=Y[:,indices[pos]].T*fac
 return out
def source(pts,other,Y,lookup,N):
 out=np.zeros((len(pts),3))
 for n,l in [(N,2),(N-1,3),(N,3)]:
  if n==0:continue
  # group by differentiated leg. For 7 total legs only paired contributions survive.
  groups={}
  for i,p in enumerate(pts):
   if len(p)!=n:continue
   for k,c in Counter(p).items():
    a=list(p);a.remove(k)
    groups.setdefault(k,[]).append((i,c,a))
  for k,items in groups.items():
   z,w,_=add(k,l)
   ids,c,rem=zip(*items)
   rem=np.array(rem,int)
   for chunk in np.array_split(np.arange(len(rem)),1+len(rem)*len(z)//8000):
    a,b=np.arange(len(chunk)*len(z))//len(z),np.tile(np.arange(len(z)),len(chunk))
    v=np.column_stack((rem[chunk[a]],z[b]))
    if v.shape[1]+len(other)>6:
     ok=np.isin(v,122-np.array(other)).any(1)
     if not ok.any():continue
     v=v[ok];a=a[ok];b=b[ok]
    y=contract(v,other,Y,lookup)
    if l==2:y[:,0]=0
    np.add.at(out,np.array(ids)[chunk[a]],(w[b]*np.array(c)[chunk[a]])[:,None]*y)
 return out
def decode_rows():
 rows=[]
 for times in time.T:
  order=sorted(zip(times,legs));segments=[]
  for t in sorted(set(times))[:-1]:
   sub=tuple((i-t,k) for i,k in order if i>t)
   delay=sum(q[k]*(t-i) for i,k in order if i<=t)*.004
   segments.append((sub,np.exp(-delay)))
  rows.append(segments)
 return rows
def run(extra,table,Y):
 lookup={}
 for k,d in table.items():
  t=np.array(list(d));s=t.argsort()
  lookup[k]=t[s],np.array(list(d.values()))[s]
 rows=decode_rows()
 plans=set(s for row in rows for s,d in row)
 values={};states={};indices={}
 for k in (1,2,3):
  for modes in sorted(set(tuple(sorted(l for t,l in sub)) for sub in plans if len(sub)==k)):
   target=tuple(np.sum([P[l] for l in modes],axis=0))
   N=k+extra
   pts,idx,A,B=block(N,target)
   indices[modes]=idx
   rem=list(legs)
   for l in modes:rem.remove(l)
   stat=insertion(pts,tuple(rem),None,table)@Y.T
   src=source(pts,tuple(rem),Y,lookup,N)
   rate=q[rem].sum()
   jobs={};maps={}
   for sub in sorted(plans):
    if tuple(sorted(l for t,l in sub))!=modes:continue
    step=sub[0][0];new=tuple(l for t,l in sub if t==step)
    rest=tuple((t-step,l) for t,l in sub if t>step)
    jobs.setdefault((new,rest),[]).append((step,sub))
   for g,cols in [(0,[0]),(.02,[1,2])]:
    M=(A+g*B).T.tocsr()
    starts=[]
    for new,rest in jobs:
     if not rest:
      z=np.zeros(len(idx));z[idx[new]]=1
     else:
      key=tuple(sorted(l for t,l in rest))
      if new not in maps:
       old=indices[key]
       assert max(map(len,old))+len(new)<=N
       maps[new]=insertion(list(old),new,idx,table).T.tocsr()
      z=maps[new]@states[g,rest]
     starts.append(z)
    # lift and its first derivative at zero gap
    G=sparse.bmat([[M,None],[sparse.csr_matrix(src[:,cols].T),-rate*sparse.eye(len(cols))]],format='csr')
    y=np.vstack((np.stack(starts,axis=1),np.zeros((len(cols),len(starts)))))
    for t in range(1,5):
     ids=[i for i,w in enumerate(jobs.values()) if max(a for a,b in w)>=t]
     if not ids:break
     y[:,ids]=expm_multiply(.004*G,y[:,ids])
     for i,w in enumerate(jobs.values()):
      for u,sub in w:
       if u!=t:continue
       z=y[:len(idx),i]
       if k<3:states[g,sub]=z.copy()
       values.setdefault(sub,np.zeros((2,3)))[0,cols]=z@stat[:,cols]
       values[sub][1,cols]=y[len(idx):,i]
   # one-generator identity for the initial leg product
   j=idx[modes]
   raw=(A@stat)[j]+np.array([0,.02,.02])*(B@stat)[j]
   values['slope',modes]=raw+src[j]
   print('sector',modes,'corrected slope',raw+src[j],flush=True)
   del A,B,G,M
 res=np.zeros((625,3,3))
 for j,row in enumerate(rows):
  if not row:continue
  res[j,0]=values[row[0][0]][0]
  for sub,w in row:
   res[j,1]+=w*values[sub][1]
   res[j,2]+=sub[0][0]*values['slope',tuple(sorted(k for t,k in sub))]
 diff=abs(res[:,2]-np.load(root/'goal03r5/slope5.npy')).max()
 print('slope error',diff,flush=True)
 assert diff<1e-12
 np.save(here6/f'joint{extra}.npy',res)
 return res
if __name__=='__main__':
 table,Y=static()
 for n in sys.argv[1:]:run(int(n),table,Y)
