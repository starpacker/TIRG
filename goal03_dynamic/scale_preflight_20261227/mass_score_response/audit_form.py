"""Independently expand fixed output radial action from each oriented tensor Wick monomial."""
from form_moments import *
from collections import defaultdict
import random
rng=random.Random(42721)
def direct(u0):
 out=defaultdict(F);visits=0
 for W,size in fh.reps():
  n=len(W)
  if n<2:continue
  base=tuple(fh.index[z]for z in W)
  # independently choose distinct oriented word; transform coefficients in this orientation.
  seen=set()
  for perm in fh.group:
   word=tuple(sorted(perm[z]for z in base))
   if word in seen:continue
   seen.add(word)
   if fh.index[u0] not in word:continue
   # identify preimage of marked output by permutation, and all distinct input marks.
   a=next(x for x in W if perm[fh.index[x]]==fh.index[u0])
   R=list(word);R.remove(fh.index[u0])
   for vi in set(R):
    v=fh.vectors[vi]
    if v==u0:continue
    b=next(x for x in W if perm[fh.index[x]]==vi)
    c=Ccanon(W,a,b)
    if not c:continue
    H=list(R);H.remove(vi);H=tuple(fh.vectors[z]for z in H)
    coef=c*fac(n-2)/multi(H)
    L=tuple(sorted(H+(v,)));out[L]+=coef
    if v==O:out[H]+=F('.824')*coef
    vv=fh.neg(v)
    if vv in H:
     T=list(H);T.remove(vv);out[tuple(T)]+=coef*H.count(vv)/hd.q[v]
    visits+=1
  assert len(seen)==size
 for H,c in out.items():
  d=len(H);z=F()
  if d:
   for v in set(H):
    R=list(H);R.remove(v);z+=Fc(u0,v,tuple(R))*F(H.count(v),d)
  if d<=3:z+=F('.824')*Fc(u0,O,H)
  if d<=2:
   for v in fh.vectors:z+=F(d+1)*Fc(u0,v,tuple(sorted(H+(fh.neg(v),))))/hd.q[v]
  assert c==z*fac(d)/multi(H),(u0,H,c,z)
 print('PASS',u0,len(out),'output coefficients, marked visits',visits,flush=True)
 return len(out)
# independent derivative trace total: each Wick word contributes its energy times sum(q_i).
E=F();D=F()
for W,size in fh.reps():
 if len(W)<2:continue
 d=len(W)-2
 for u in set(W):
  H=list(W);H.remove(u)
  for v in set(H):
   R=H.copy();R.remove(v);R=tuple(R)
   z=Ccanon(W,u,v)*fac(d)/multi(R)
   m=size*z*z*wc(R);E+=m;D+=m*sum(hd.q[i]for i in R)
r=json.load(open(here/'form_moments.json'))
for key,z in [('form',E),('derivative',D)]:assert z<=F(r[key]['gamma2'])<=z+F(1,10**20)
print('PASS independent F/DF Gaussian mass identity',flush=True)
# full fixed zero output and one original camera output; audit exact signed polynomial.
n=direct(O)+direct((1,0,0));print('PASS total',n,flush=True)
