"""First C/B mixed future coefficients for the fixed canonical witness. Numerical only."""
from canonical_backward_bounded_cache import *
from fixed_witness_ou_second_operator import Bact,f2
Bact=lru_cache(maxsize=48)(Bact.__wrapped__)
f2=lru_cache(maxsize=100000)(f2.__wrapped__)
def forward_cb(future,t):
    P=[{():1.},{},{},{}];prev=.004*max(s for s,k in future)
    def prop(dt):
       nonlocal P
       if dt<1e-16:return
       Q=[defaultdict(float)for _ in range(4)]
       for j,p in enumerate(P):
          for w,v in p.items():
             a=rate(w);Q[j][w]+=v*np.exp(-a*dt)
             if j==0:
                for r,op,op2 in [(1,lambda w:Cpass(w,len(w)+2),Bact),(2,Bact,lambda w:Cpass(w,len(w)+2))]:
                   for u,c in op(w):
                      b=rate(u);Q[r][u]+=v*c*f1(a,b,dt)
                      for z,d in op2(u):Q[3][z]+=v*c*d*f2(a,b,rate(z),dt)
             elif j in [1,2]:
                op=Bact if j==1 else lambda w:Cpass(w,len(w)+2)
                for u,c in op(w):Q[3][u]+=v*c*f1(a,rate(u),dt)
       P=Q
    for s in sorted(set(s for s,k in future),reverse=True):
       ts=.004*s;prop(prev-ts);prev=ts
       for s0,k in future:
          if s0!=s:continue
          Q=[]
          for p in P:
             z=defaultdict(float)
             for w,v in p.items():
                for u,c in multxpoly(w,k):z[u]+=v*c
             Q.append(z)
          P=Q
    prop(prev-t);return P[3]
def export(t):
    st=time.time();G=defaultdict(lambda:defaultdict(float));W=CanonicalDuhamel(RefChain(.001))
    for word,c in build_mons(W).items():
       p=tuple((s,k)for s,k in word if s*.004<t);f=tuple((s,k)for s,k in word if s*.004>t)
       if not f:continue
       for u,v in forward_cb(f,t).items():G[p][u]+=c*v
       print('mixed forward',t,len(G),len(G[p]),time.time()-st,flush=True)
    path=here/f'canonical_backward_mixed_groups_{t:.3f}.dat'
    with path.open('w')as out:
       print(len(G),repr(t),file=out)
       for past,P in G.items():
          print(len(past),len(P),*sum(([int(s),int(k)]for s,k in past),[]),file=out)
          for w,a in P.items():print(len(w),format(a,'.17g'),*w,file=out)
    res=dict(scope='numeric first passive-active mixed conditional coefficients, exact physical residual not yet evaluated',t=t,groups=len(G),words=sum(map(len,G.values())),rows=[dict(past=[[int(s),int(k)]for s,k in p],ranks=dict(Counter(map(len,P))))for p,P in G.items()],elapsed=time.time()-st)
    (path.with_suffix('.json')).write_text(json.dumps(res,indent=2)+'\n');print(res,flush=True)
if __name__=='__main__':export(float(os.environ.get('TIRG_T','.013')))
