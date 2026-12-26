"""Independent reverse Wick product audit of each possible visible coefficient."""
from conditional_lift import *
def project_reverse(k,M,vis,W):
 # <M G, :Y_-W:>_gamma / mass(W), multiply the test and M first.
 T=tuple(sorted(fh.neg(w)for w in W));acc=F(0)
 for i,table in M.items():
  for H,x in table.items():
   def rec(a,drop,mask,v):
    R=tuple(sorted(tuple(j for p,j in enumerate(H)if not drop>>p&1)+tuple(j for p,j in enumerate(T)if not mask>>p&1)))
    if len(R)<=4:
     U=tuple(sorted(fh.neg(r)for r in R))
     assert total(U)==i
     z=g(i,U)
     if z:yield v*z*wc(R)
    for p in range(a,len(H)):
     for l,j in enumerate(T):
      if not mask>>l&1 and j==fh.neg(H[p]):
       yield from rec(p+1,drop|(1<<p),mask|(1<<l),v/q[j])
   acc+=x*sum(rec(0,0,0,F(1)),F())
 return vis.get(W,0)+acc/wc(W)
def main():
 W={};counts={}
 for k in V:
  M,vis=build(k);found=product_project(k,M,vis)
  ref={}
  for d in range(7):
   for T in combinations_with_replacement(V,d):
    if total(T)!=k:continue
    ref[T]=project_reverse(k,M,vis,T)
  assert {T:x for T,x in ref.items()if x}==found,k
  counts[str(k)]=len(ref);W[k]=found
  print(k,len(ref),'independent reverse projection PASS',flush=True)
 X=potential_project(W)
 stored=json.load(open(here/'first_projection.json'))['coefficients']
 for k,tab in X.items():
  assert {tuple(tuple(i)for i in H):F(x)for H,x in stored[str(k)]}=={H:x for H,x in tab.items()if x}
 print('All visible coefficients, including zeros, and final exact solenoidal projection verified.',flush=True)
 (here/'audit_projection.json').write_text(json.dumps(dict(status='PASS',all_possible_words=counts,total=sum(counts.values())),indent=2))
if __name__=='__main__':main()
