"""Joint interacting diagnostics. No new paths, no closure as error bar."""
from trees import root,time
from pathlib import Path
import sys,inspect
sys.path.insert(0,str(root/'goal03r'))
import closure
from closure import *
from trees import xyz as camera
exec(inspect.getsource(dynamic).replace('dynamic(N)','block(N,target)').replace(' target=(2,2,0)',''))
folder=Path(__file__).parent
def insertion(pts,other,idx,table):
 i=[];j=[];v=[]
 for row,p in enumerate(pts):
  common=sum((122-x) in p for x in other)
  for l in range(min(len(p),common)+1):
   for a in it.combinations(range(len(other)),l):
    for b in it.permutations(range(len(p)),l):
     if any(other[x]+p[y]!=122 for x,y in zip(a,b)):continue
     z=tuple(sorted([k for t,k in enumerate(p) if t not in b]+[k for t,k in enumerate(other) if t not in a]))
     if idx is not None:
      if z not in idx:continue
      col=idx[z]
     else:
      if len(z)>6:continue
      col=table[len(z)][canon(np.array([z],dtype=int))[0]]
     i.append(row);j.append(col);v.append(1/math.prod(q[other[x]] for x in a))
 return sparse.csr_matrix((v,(i,j)),shape=(len(pts),len(idx) if idx is not None else sum(map(len,table.values()))))
def run(N,table,Y):
 # For each possible split, group legs at equal time; propagate to the next earlier insertion
 legs=tuple(H[tuple(a)] for a in camera)
 assert sum((np.array(P[l]) for l in legs)).tolist()==[0,0,0]
 rows=[tuple(sorted(zip(t,legs))) for t in time.T]
 plans=set()
 for row in rows:
  for s in set(t for t,l in row):
   sub=tuple((t-s,l) for t,l in row if t>s)
   if sub:plans.add(sub)
 values={};states={};indices={}
 for k in (1,2,3):
  for modes in sorted(set(tuple(sorted(l for t,l in sub)) for sub in plans if len(sub)==k)):
   target=tuple(xyz0 for xyz0 in np.sum([P[l] for l in modes],axis=0))
   pts,idx,A,B=block(N,target)
   indices[modes]=idx
   rem=list(legs)
   for l in modes:rem.remove(l)
   # at most degree six is retained in the static solve
   stat=insertion(pts,tuple(rem),None,table)@Y.T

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
       maps[new]=insertion(list(old),new,idx,table).T.tocsr()
      z=maps[new]@states[g,rest]
     starts.append(z)
    y=np.stack(starts,axis=1)
    for t in range(1,5):
     ids=[i for i,w in enumerate(jobs.values()) if max(a for a,b in w)>=t]
     if not ids:break
     y[:,ids]=expm_multiply(.004*M,y[:,ids])
     for i,w in enumerate(jobs.values()):
      for u,sub in w:
       if u!=t:continue
       if k<3:states[g,sub]=y[:,i].copy()
       values.setdefault(sub,np.zeros(3))[cols]=y[:,i]@stat[:,cols]
   del A,B,M
 data=np.array([values[tuple((t-row[0][0],l) for t,l in row if t>row[0][0])] if row[0][0]!=row[-1][0] else np.zeros(3) for row in rows])
 # diagonal all-equal entries drop under reversal
 pair=data.reshape((5,5,5,5,3))
 W=np.array([pair[j,j,0,0]-pair[0,0,j,j] for j in range(1,5)])
 print('check against 03R',W,flush=True)
 if N==4:assert abs(W[0,2]-3.63536710e-8)<1e-15
 np.save(folder/f'mom{N}.npy',data)
 for name in ('switch','contrast'):
  W=np.load(folder/(name+'.npz'))['dual']
  print('N',N,name,'passive/5/6',W@data,'paired',(W@data[:,1:]-W@data[:,[0]]),flush=True)
if __name__=='__main__':
 table,Y=static()
 for n in sys.argv[1:]:run(int(n),table,Y)
