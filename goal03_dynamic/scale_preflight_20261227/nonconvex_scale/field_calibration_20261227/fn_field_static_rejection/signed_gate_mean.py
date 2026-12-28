"""Exact Eν T Eη(ell_h+P4) by source Wick pairing, source c=2.4.
P4 includes first harmonic nonlinear mean correction only.
"""
import sys,json,math,itertools
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from mpmath import iv
P=Path(__file__).parent;sys.path.insert(0,str(P.parent/'fn_field_L4'));sys.path.insert(0,str(P.parent))
from harmonic_rejection_T import Traw,h,N,Q,D,nv
from mh_weak_B_short_time_selection import K,wickify
iv.dps=45
s=[1/(F(int(k))+F(12,5))for k in K]
T=defaultdict(F)
for t,c in Traw().items():
 for u,w in wickify(t,s).items():T[u]+=c*w
one=[F(1)]*N;X=one;M=D;L=[-h*q for q in Q];QX=list(map(F,Q));QM=[q*d for q,d in zip(Q,D)];QQM=[q*q*d for q,d in zip(Q,D)]
def linpair(a,b):return sum(x*y*v for x,y,v in zip(a,b,s))
def ordinary(A):
 if not A:return F(1)
 return sum((linpair(A[0],A[j])*ordinary(A[1:j]+A[j+1:])for j in range(1,len(A))),F(0))
def moment(fields):
 k=len(fields);val=F(0)
 cov=[[f[N-1-i]*s[i]for i in range(N)]for f in fields]
 # Cache unpaired field moments by index set.
 rem={}
 for d in (0,2,4):
  if d>k:continue
  for jet in itertools.permutations(range(k),d):
   q=tuple(j for j in range(k)if j not in jet)
   if q not in rem:rem[q]=ordinary([fields[j]for j in q])
   if not rem[q]:continue
   val+=rem[q]*sum((w*math.prod(cov[j][i]for j,i in zip(jet,t))for t,w in T.items()if len(t)==d),F(0))
 return val
v=nv*N; cq=nv*sum(Q);tm=T[()]
terms={}
terms['harmonic']=-h/4*(moment([QM,QM])-moment([QX,QX])+nv*sum(q*q for q in Q)*tm)
terms['trapezoid']=(moment([X,L,L,L])+3*v*moment([X,L]))/12+(moment([L,L,L,L])+6*v*moment([L,L])+3*v*v*tm)/24
terms['cross']=-h/12*(moment([QM,M,M,M])-moment([QX,X,X,X])+3*v*moment([QM,M])+3*cq*(moment([M,M])+v*tm))
terms['first_harmonic_shift']=h*h/12*moment([QQM,X,X,X])
q=sum(terms.values(),F(0))
print({k:float(v)for k,v in terms.items()},float(q),flush=True)
out=dict(scope='exact signed reference gate mean under Gaussian source (no actual nonlinear higher shifts, no physics)',terms={k:[x.numerator,x.denominator]for k,x in terms.items()},total=[q.numerator,q.denominator],total_display=float(q))
(P/'SIGNED_GATE_MEAN.json').write_text(json.dumps(out,indent=2)+'\n')
