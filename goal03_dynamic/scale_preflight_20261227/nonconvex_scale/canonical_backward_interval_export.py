"""Outward exact rational P1 groups over a frozen time cell, including OU bridge coefficients."""
from certify_fixed_witness_M1_exact import *
from fixed_witness_canonical import CanonicalDuhamel
from physical_quartic_batch_tangent import Basis
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
import sys
# Retain previous exact physical C and mathematical Wick algebra.
@lru_cache(maxsize=30000)
def E(a,l,h):
    # exp[-a dt] across dt in [l,h]; rate a/500
    lo=ex(-F(a,500)*h)[0];hi=ex(-F(a,500)*l)[1]
    return I(lo)[0],I(hi)[1]
@lru_cache(maxsize=30000)
def F1(a,b,l,h):
    a,b=sorted((a,b))
    if a==b:return scale(I(l)[:1]+I(h)[1:],E(a,l,h))
    eb=E(b-a,l,h)
    v=minus(ONE,eb)
    return divr(scale(E(a,l,h),v),F(b-a,500))
def step(P,l,h):
    if not h:return P
    Q=[{},{}]
    for j,p in enumerate(P):
       for w,v in p.items():
          a=rt(w);addto(Q[j],w,scale(v,E(a,l,h)))
          if j==0:
             for u,c in actC(w):addto(Q[1],u,scale(scale(v,c),F1(a,rt(u),l,h)))
    return Q
def back(future,l,h):
    P=[{():ONE},{}];prev=F(max(s for s,k in future),250)
    for s in sorted(set(s for s,k in future),reverse=True):
       t=F(s,250);P=step(P,prev-t,prev-t);prev=t
       for s0,k in future:
          if s0!=s:continue
          Q=[]
          for p in P:
             z={}
             for w,v in p.items():
                for u,c in mr(w,k):addto(z,u,scale(v,I(c)))
             Q.append(z)
          P=Q
    return step(P,prev-h,prev-l)[1]
def run(l,h):
    st=time.time();assert l<=h;W=CanonicalDuhamel(RefChain(.001));B=Basis();mons={}
    for j,v in W.v.items():
       ix=tuple(int(M.idx[tuple(k)])for k in B.W[j])
       for ts,sign in [(B.T[j],v/2),(B.R[j],-v/2)]:
          ts=tuple(map(int,ts));addto(mons,tuple(sorted(zip(ts,ix))),I(sign))
          for a,b in combinations(range(4),2):
             if ix[a]+ix[b]!=N-1:continue
             rest=[z for z in range(4)if z not in [a,b]]
             c=scale(I(-sign*VV[ix[a]]),E(qi[ix[a]],F(abs(ts[a]-ts[b]),250),F(abs(ts[a]-ts[b]),250)))
             addto(mons,tuple(sorted((ts[k],ix[k])for k in rest)),c)
    G=defaultdict(dict)
    for word,c in mons.items():
       if not word or c==ZERO:continue
       # A boundary slot is assigned to the past when it is at the left endpoint.
       past=tuple((s,k)for s,k in word if F(s,250)<=l)
       future=tuple((s,k)for s,k in word if F(s,250)>=h and F(s,250)>l)
       assert len(past)+len(future)==len(word)
       if not future:continue
       for u,v in back(future,l,h).items():addto(G[past],u,scale(c,v))
    # integer fixed point input read exactly into long double (all entries <2^63).
    dd=2**62
    def dy(v):return (v[0]*dd//D,-(-v[1]*dd//D))
    def exact(v):x=I(v);return dy(x)
    path=here/f'canonical_backward_interval_{float(l):.7f}_{float(h):.7f}.dat'
    qnew=[F(int(x),1)+F(3,2) for x in K]
    vnew=[1/z for z in qnew];cl=F(987,500)-sum(vnew)/2
    with path.open('w')as f:
       print(len(G),float(l),float(h),file=f)
       # coefficient intervals, physical comparison Wick v,dv; cl; exp bridge and residual covariance.
       print(*exact(cl),file=f)
       for i in range(N):print(*exact(vnew[i]),*exact(vnew[i]-VV[i]),file=f)
       for s in range(4):
          for i in range(N):
             qn=int(qnew[i]*500);print(*dy(E(qn,l-F(s,250),h-F(s,250))) if F(s,250)<=l else (0,0),file=f)
       for s in range(4):
          for u in range(4):
             for i in range(N):
                if F(max(s,u),250)>l:print(0,0,file=f);continue
                qn=int(qnew[i]*500);a=F(abs(s-u),250);b=2*l-F(s+u,250);c=2*h-F(s+u,250)
                print(*dy(scale(I(vnew[i]),minus(E(qn,a,a),E(qn,b,c)))),file=f)
       for past,P in G.items():
          print(len(past),len(P),*sum(([s,k]for s,k in past),[]),file=f)
          for w,v in P.items():print(len(w),*dy(v),*w,file=f)
    out=dict(scope='outward input coefficient intervals for fixed point/time cell; output norm not yet bounded',l=str(l),h=str(h),groups=len(G),words=sum(map(len,G.values())),maxwidth=max((v[1]-v[0])/D for P in G.values()for v in P.values()),elapsed=time.time()-st)
    print(out,flush=True);(path.with_suffix('.json')).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run(F(sys.argv[1]),F(sys.argv[2]))
