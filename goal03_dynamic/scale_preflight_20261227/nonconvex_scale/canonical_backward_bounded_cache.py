"""Exact-in-algebra Gaussian L2 of signed passive backward residual at chosen time.
Past OU slots decomposed into state mean plus independent conditional Gaussian noise."""
from canonical_passive_backward_residual_screen import *
from math import factorial,prod
from collections import Counter
from functools import lru_cache
from quartic_gaussian_weak_response import pairs,ks,add as kadd,sub as ksub
from quartic_mixed_physical_response import triples
from itertools import permutations
import os
# Bound imported caches; original two full-dictionary runs exceeded memory.
rate=lru_cache(maxsize=40000)(rate.__wrapped__)
multxpoly=lru_cache(maxsize=8000)(multxpoly.__wrapped__)
Cpass=lru_cache(maxsize=12)(Cpass.__wrapped__)
f1=lru_cache(maxsize=20000)(f1.__wrapped__)
# same first C propagation, returns Wick coefficients qref
def forward_wick(future,t):
    P=[{():1.},{}];prev=.004*max(s for s,k in future)
    def prop(dt):
       nonlocal P
       if dt<1e-16:return
       out=[defaultdict(float),defaultdict(float)]
       for l,p in enumerate(P):
          for w,v in p.items():
             a=rate(w);out[l][w]+=v*np.exp(-a*dt)
             if l==0:
                for u,c in Cpass(w,len(w)+2):out[1][u]+=v*c*f1(a,rate(u),dt)
       P=out
    for ts in sorted(set(s for s,k in future),reverse=True):
       prop(prev-ts*.004);prev=ts*.004
       for s,k in future:
          if s!=ts:continue
          out=[]
          for p in P:
             z=defaultdict(float)
             for w,v in p.items():
                for u,c in multxpoly(w,k):z[u]+=v*c
             out.append(z)
          P=out
    prop(prev-t);return P[1]
def run35(t=.001,mc=1.5):
    st=time.time();W=CanonicalDuhamel(RefChain(.001));mons=build_mons(W);vv=1/(K+mc);delta=vv-1/q;keys0=list(map(tuple,M.keys));cL=2.974-1-vv.sum()/2
    @lru_cache(maxsize=1000)
    def conv(w):
       if not w:return (((),1.),)
       i=w[0];r=w[1:];z=defaultdict(float)
       for u,c in conv(r):z[(i,)+u]+=c
       for j,k in enumerate(r):
          if i+k==N-1:
             for u,c in conv(r[:j]+r[j+1:]):z[u]+=c*delta[i]
       return tuple(z.items())
    @lru_cache(maxsize=8)
    def comp_C(w):
       p=defaultdict(float)
       for j,i in enumerate(w):
          rem=w[:j]+w[j+1:]
          for rank,c in [(1,cL),(3,-1/6)]:
             for nc in range(min(rank,len(rem))+1):
                for sel in combinations(range(len(rem)),nc):
                   tar=keys0[i]
                   for k in sel:tar=kadd(tar,keys0[rem[k]])
                   ext=tuple(rem[k]for k in range(len(rem))if k not in sel)
                   pre=c*factorial(rank)/factorial(rank-nc)*prod(vv[rem[k]]for k in sel);r=rank-nc
                   if r==3:items=triples(tar)
                   elif r==2:items=pairs(tar)
                   elif r==1:
                      z=ks.get(tar,-1);items=(((z,),1),)if z>=0 else ()
                   else:items=(((),1),)if tar==(0,0,0)else ()
                   for u,m in items:p[tuple(sorted(u+ext))]+=pre*m
       return tuple(p.items())
    @lru_cache(maxsize=2000)
    def mulx(w,i):
       out=defaultdict(float);out[tuple(sorted(w+(i,)))]+=1
       for j,k in enumerate(w):
          if k+i==N-1:out[w[:j]+w[j+1:]]+=vv[i]
       return tuple(out.items())
    def resid_cov(a,b,herm=False):
       s,i=a;u,j=b
       if (i!=j)if herm else (i+j!=N-1):return 0.
       x=.004*s;y=.004*u;z=K[i]+mc
       return (np.exp(-z*abs(x-y))-np.exp(-z*(2*t-x-y)))/z
    @lru_cache(maxsize=4000)
    def mulres(w,a):
       out=defaultdict(float);out[tuple(sorted(w+(a,)))]+=1.
       for i,b in enumerate(w):
          c=resid_cov(a,b)
          if c:out[w[:i]+w[i+1:]]+=c
       return tuple(out.items())
    # group signed future conditional polys by identical earlier raw product.
    G=defaultdict(lambda:defaultdict(float))
    for word,v in mons.items():
       past=tuple((s,k)for s,k in word if s*.004<t);future=tuple((s,k)for s,k in word if s*.004>t)
       if not future:continue
       for u,c in forward_wick(future,t).items():G[past][u]+=v*c
       print("forward",t,len(G),len(G[past]),flush=True)
    # current word -> residual word coefficients (real); compute complex norm as conservative real-part bound.
    A=defaultdict(lambda:defaultdict(float))
    for j,(past,P) in enumerate(G.items()):
       p=defaultdict(float)
       for w,a in P.items():
          for u,c in conv(w):p[u]+=a*c
       Q=defaultdict(float)
       for w,a in p.items():
          if not a:continue
          for u,c in comp_C(w):Q[u]+=a*c
       # apply prior raw observations as mean*current plus residual, Wick in both independent groups
       Z={(w,()):a for w,a in Q.items()if a}
       for s,i in past:
          z=defaultdict(float);a=np.exp(-(K[i]+mc)*(t-.004*s))
          for (w,u),c in Z.items():
             for w2,b in mulx(w,i):z[w2,u]+=c*a*b
             for u2,b in mulres(u,(s,i)):z[w,u2]+=c*b
          Z=z
       for (w,u),c in Z.items():A[w][u]+=c
       del Z,Q,p
       print('t',t,'pattern',j+1,len(G),'Q',len(Q),'state words',len(A),'elapsed',time.time()-st,flush=True)
    @lru_cache(maxsize=30000)
    def gram(u,v):
       if len(u)!=len(v):return 0.
       if not u:return 1.
       if sorted(k for s,k in u)!=sorted(k for s,k in v):return 0.
       return sum(prod(resid_cov(a,b,True)for a,b in zip(u,p))for p in permutations(v))
    total=0.;rankmass=defaultdict(float);nterm=0
    for w,P in A.items():
       wt=prod(vv[i]for i in w)*prod(factorial(n)for n in Counter(w).values())
       z=0
       for u,a in P.items():
          for v,b in P.items():
             g=gram(u,v)
             if g:z+=a*b*g
       total+=wt*z;rankmass[len(w)]+=wt*z;nterm+=len(P)
    out=dict(scope='exact-in-algebra signed Gaussian backward residual L2 at specific time, numerical coefficient arithmetic; actual time interval not certified',t=t,m=mc,state_words=len(A),terms=nterm,by_state_rank=dict(rankmass),Gaussian_complex_RMS_upper=float(np.sqrt(max(total,0))),elapsed=time.time()-st)
    (here/f'canonical_backward_exact_gaussian_{t:.3f}.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run35(float(os.environ.get('TIRG_T','.001')))
