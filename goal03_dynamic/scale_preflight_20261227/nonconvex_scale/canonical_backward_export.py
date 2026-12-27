"""Export compact signed future P1 groups for C++ sparse Gaussian contraction."""
from canonical_backward_bounded_cache import *
def export(t):
    W=CanonicalDuhamel(RefChain(.001));mons=build_mons(W);G=defaultdict(lambda:defaultdict(float))
    for word,v in mons.items():
       p=tuple((s,k)for s,k in word if s*.004<t);f=tuple((s,k)for s,k in word if s*.004>t)
       if f:
          for u,c in forward_wick(f,t).items():G[p][u]+=v*c
    with open(here/f'canonical_backward_groups_{t:.3f}.dat','w')as out:
       print(len(G),repr(t),file=out)
       for past,P in G.items():
          print(len(past),len(P),*sum(([int(s),int(k)]for s,k in past),[]),file=out)
          for w,a in P.items():print(len(w),format(a,'.17g'),*w,file=out)
    print(t,len(G),sum(map(len,G.values())),flush=True)
if __name__=='__main__':export(float(os.environ.get('TIRG_T','.013')))
