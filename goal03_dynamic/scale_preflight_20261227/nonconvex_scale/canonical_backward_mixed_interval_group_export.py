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
# bounded caches for the considerably larger two-insertion algebra
actC=lru_cache(maxsize=128)(actC.__wrapped__)
actB=lru_cache(maxsize=256)(actB.__wrapped__)
@lru_cache(maxsize=20000)
def F2(a,b,c,l,h):
    rates=sorted((a,b,c));A=max(rates);zmax=F(A-min(rates),500)*h
    H=[ONE]+[ZERO]*63
    for r in rates:
       z=F(A-r,500);jj=(I(z*l)[0],I(z*h)[1])
       for i in range(1,len(H)):H[i]=plus(H[i],scale(jj,H[i-1]))
    y=ZERO
    for i,x in enumerate(H):y=plus(y,divr(x,F(factorial(i+2))))
    assert zmax<65
    rem=zmax**64/F(factorial(64)*factorial(2))/(1-zmax/65)
    y=plus(y,(0,I(rem)[1]))
    return scale(scale(E(A,l,h),(I(l*l)[0],I(h*h)[1])),y)
def step(P,l,h):
    if not h:return P
    Q=[{}, {}, {}, {}]
    for j,p in enumerate(P):
       for w,v in p.items():
          a=rt(w);addto(Q[j],w,scale(v,E(a,l,h)))
          if j==0:
             for r,op,op2 in [(1,actC,actB),(2,actB,actC)]:
                for u,c in op(w):
                   b=rt(u);z=scale(v,c);addto(Q[r],u,scale(z,F1(a,b,l,h)))
                   for v2,d in op2(u):addto(Q[3],v2,scale(scale(z,d),F2(a,b,rt(v2),l,h)))
          elif j in [1,2]:
             op=actB if j==1 else actC
             for u,c in op(w):addto(Q[3],u,scale(scale(v,c),F1(a,rt(u),l,h)))
    return Q
def back(future):
    P=[{():ONE},{},{},{}];prev=F(max(s for s,k in future),250)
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
    return P,prev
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
    pre={}
    for word,c in mons.items():
       if not word or c==ZERO:continue
       past=tuple((s,k)for s,k in word if F(s,250)<=l)
       future=tuple((s,k)for s,k in word if F(s,250)>=h and F(s,250)>l)
       assert len(past)+len(future)==len(word)
       if not future:continue
       P,prev=back(future);key=(past,prev)
       Q=pre.setdefault(key,[{}, {}, {}, {}])
       for i,q0 in enumerate(P):
          for w,v in q0.items():addto(Q[i],w,scale(c,v))
       print('pre-final mixed group',len(pre),[len(x)for x in Q],time.time()-st,flush=True)
    G=defaultdict(dict)
    for j,((past,prev),P) in enumerate(pre.items()):
       for u,v in step(P,prev-h,prev-l)[3].items():addto(G[past],u,v)
       print('mixed interval signed group',j+1,len(pre),len(G[past]),time.time()-st,flush=True)
    # integer fixed point input read exactly into long double (all entries <2^63).
    dd=2**62
    def dy(v):return (v[0]*dd//D,-(-v[1]*dd//D))
    def exact(v):x=I(v);return dy(x)
    path=here/f'canonical_backward_mixed_group_interval_{float(l):.7f}_{float(h):.7f}.dat'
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
    out=dict(scope='outward signed pre-final grouped mixed C/B input coefficient intervals for fixed time cell; C derivative norm not yet bounded',l=str(l),h=str(h),groups=len(G),words=sum(map(len,G.values())),maxwidth=max((v[1]-v[0])/D for P in G.values()for v in P.values()),elapsed=time.time()-st)
    print(out,flush=True);(path.with_suffix('.json')).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run(F(sys.argv[1]),F(sys.argv[2]))
