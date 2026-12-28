"""Exact unmasked paired high-symbol coefficients through N^-2, source-only.
Uses time cuts and fast-convolution moments, all slow exponentials represented symbolically.
"""
from connected_trees import graphs
from compute_connected import momentum, patterns
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter,defaultdict
from math import factorial,prod
import json,argparse
h=F(1,250); b=(1,1,0);c=(1,2,0);neg=lambda p:tuple(-x for x in p);external=[b,neg(b),c,neg(c)]

def adddict(a,b,scale=1):
 for k,v in b.items():a[k]+=v*scale

def clean(a):return {k:v for k,v in a.items()if v}
@lru_cache(None)
def ekernel(l):
 l=tuple(sorted(l))
 if l[0]==l[-1]:return {l[0]:h**(len(l)-1)/factorial(len(l)-1)}
 d=defaultdict(F);adddict(d,ekernel(l[:-1]),1/(l[-1]-l[0]));adddict(d,ekernel(l[1:]),-1/(l[-1]-l[0]));return clean(d)
def eprime(l):
 if len(l)==1:return {l[0]:-l[0]}
 d=defaultdict(F);adddict(d,ekernel(l[:-1]));adddict(d,ekernel(l),-l[-1]);return clean(d)

def pp(a,b):return [sum((a[j]*b[i-j]for j in range(i+1)),F(0))for i in range(3)]
def factor(q,inv):
 A,B,C=q
 if A:
  if inv:return 2,[1/A,-B/A**2,B*B/A**3-C/A**2]
  return -2,[A,B,C]
 assert not B
 return 0,[1/C if inv else C,F(0),F(0)]
def qsum(qs):
 qs=tuple(qs);return tuple(sum((q[i]for q in qs),F(0))for i in range(3))

def prep(nj,nu):
 n=4+nj+nu;gg,_=graphs(nj,nu);out=[]
 for (resp,cov),mult in gg.items():
  edges=resp+cov;free,flow=momentum(edges,n,external);inputs=[]
  for j in range(4,4+nj):
   ii=[i for i,(a,b)in enumerate(resp)if b==j]+[len(resp)+i for i,(a,b)in enumerate(cov)if a==j or b==j];inputs.append(ii)
  pat=Counter(patterns(resp,cov,n,[0,1]));pat.subtract(patterns(resp,cov,n,[2,3]));pat={x:v for x,v in pat.items()if v};masks={m for pre,post in pat for m in pre+post};bits={m:[i for i in range(len(edges))if m>>i&1]for m in masks}
  out.append((flow,inputs,len(resp),len(edges),mult,pat,bits))
 return out

def mixed_target(r):
 d=defaultdict(F)
 for flow,inp,nr,ne,mult,pat,bits in prep(2,0):
  assert all(s==0 for s,_ in flow)
  kk=[F(9*sum(v*v for v in p))for _,p in flow];q=[k+r for k in kk];coeff=F(mult,2)*sum(kk[i]+kk[j]for i,j in inp)/prod(q[nr:]);cuts={m:sum(q[i]for i in inds)for m,inds in bits.items()}
  for (pre,post),mp in pat.items():adddict(d,ekernel(tuple(sorted(cuts[m]for m in post))),mp*coeff/prod(cuts[m]for m in pre))
 return clean(d)

def asymptotic(r,n,prepared):
 out=[defaultdict(F)for _ in range(3)];cnt=Counter()
 for flow,inp,nr,ne,mult,pat,bits in prepared:
  kk=[(F(9*s*s),F(18*s)*sum((n[d]*p[d]for d in range(3)),F(0)),F(9*sum(v*v for v in p)))for s,p in flow]
  q=[(a,b,c+r)for a,b,c in kk];P=0;ser=[F(-mult,6),F(0),F(0)]
  for i,j in inp:
   v=qsum((kk[i],kk[j])); a,s=factor(v,False);P+=a;ser=pp(ser,[-x for x in s])
  for v in q[nr:]:a,s=factor(v,True);P+=a;ser=pp(ser,s)
  cuts={m:qsum(q[i]for i in ids)for m,ids in bits.items()}
  for (pre,post),mp in pat.items():
   power=P;ss=[v*mp for v in ser]
   for m in pre:a,z=factor(cuts[m],True);power+=a;ss=pp(ss,z)
   fast=[cuts[m]for m in post if cuts[m][0]];slow=tuple(sorted(cuts[m][2]for m in post if not cuts[m][0]));
   if not slow:cnt['all_fast']+=1;continue
   for a in fast:pw,z=factor(a,True);power+=pw;ss=pp(ss,z)
   assert power>=0
   cnt[str(power)]+=1
   if power>2:continue
   G=ekernel(slow)
   for i in range(3-power):adddict(out[power+i],G,ss[i])
   if power==0 and fast:adddict(out[2],eprime(slow),-ss[0]*sum((1/a[0]for a in fast),F(0)))
 return [clean(a)for a in out],dict(cnt)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--r',default='2.974');a=p.parse_args();r=F(a.r);P=prep(2,1);M=mixed_target(r);target={k:-F(4,9)*v for k,v in M.items()};dirs=[(F(1),F(0),F(0)),(F(0),F(1),F(0)),(F(0),F(0),F(1)),(F(3,5),F(4,5),F(0)),(F(3,5),F(0),F(4,5)),(F(0),F(3,5),F(4,5))];out=[]
 for n in dirs:
  z,cnt=asymptotic(r,n,P);diff=defaultdict(F,z[2]);adddict(diff,target,-1);d=clean(diff);out.append({'direction':list(map(str,n)),'t0_terms':{str(k):str(v)for k,v in z[0].items()},'t1_terms':{str(k):str(v)for k,v in z[1].items()},'t2_minus_target_terms':{str(k):str(v)for k,v in d.items()},'pattern_power_counts':cnt,'target_terms':len(target)})
 print(json.dumps({'r':str(r),'target_exp_coefficients':{str(k):str(v)for k,v in target.items()},'directions':out},indent=2))
