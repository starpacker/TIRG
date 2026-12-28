"""B two-frame triad weak witness, exact known passive static mathematics.
No physical data, no trajectories. Current includes frozen g (epsilon derivative).
"""
from pathlib import Path
import sys,json,math
from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import permutations,product
from functools import lru_cache
from decimal import Decimal,localcontext
P=Path(__file__).resolve().parent;BASE=P.parent
sys.path.insert(0,str(BASE))
from passive_conditional_high_dual_qmc import FieldStrang,PARAM,H,CAM
from passive_R5_weak_C_sym_native import native_norm
from passive_R5_weak_C_sym_tensor import residual_coeff as orig_residual
from mpmath import iv
iv.dps=60;I=iv.mpf
def ii(x):return I(x.numerator)/x.denominator
def up(x):return math.nextafter(float(x.b),math.inf)
def lo(x):return math.nextafter(float(x.a),-math.inf)
R=int(sys.argv[1])if len(sys.argv)>1 else 5;M=FieldStrang(R,PARAM[R][0],0,H).model;N=M.N
W=[tuple(map(int,q))for q in M.keys];ix={q:i for i,q in enumerate(W)};neg=lambda i:N-1-i
K=[int(x)for x in M.K];m,r,u,g=map(lambda x:F(float(x)),(M.m[0],M.rs[0],M.u,M.g));s=[1/(F(k)+m)for k in K];lam=[F(k)+m for k in K]
S2=[F(1)]*3
D={2:'1.205727436382',4:'1.532160859907',6:'1.995267486160',8:'2.778613830253'} if R==5 else {2:'1.121298128348',4:'1.236079836293',6:'1.360447313049'}
if R==3:D={int(k):str(v) for k,v in json.load(open(BASE/'fn_history_R3_proof/DENSITY.json'),parse_float=str)['D'].items()}
CV=iv.sqrt(I(D[2])**2-1);EY=I('.268239738012' if R==5 else ('.131' if R==4 else '.112'))
# p,q,l are actual camera modes with neutral charge; m is high leg.
c0=(CAM['B'][0],tuple(-z for z in CAM['B'][1]),tuple(-z for z in CAM['B'][2]))
assert all(sum(q[j]for q in c0)==0 for j in range(3))
orb={tuple(ix[tuple(z[j]*q[t[j]]for j in range(3))]for q in c0)for t in permutations(range(3))for z in product((-1,1),repeat=3)};assert len(orb)==24
# derivative of Re(T), keeping only high leg, subtract Gaussian gradient.
Ws=defaultdict(lambda:defaultdict(F));total=lam[ix[c0[0]]]+lam[ix[c0[1]]]+lam[ix[c0[2]]];b=lam[ix[c0[2]]]/total
for t in orb:
 for a in range(3):
  others=tuple(sorted(t[:a]+t[a+1:]))
  Ws[t[a]][others]+=(F(a==2)-b)/len(orb)
# Both orientations of real part included through inversion orbit, no extra factor1/2.
assert all(Ws[neg(k)][tuple(sorted(neg(i)for i in w))]==c for k,d in Ws.items()for w,c in d.items())
# Exact Wick covariance and Gaussian-divergence identity.
U=defaultdict(lambda:defaultdict(F))
for k,d in Ws.items():
 for w,c in d.items():U[k][w]=c/(lam[k]+sum(lam[i]for i in w))
B=defaultdict(lambda:defaultdict(F))
for l,d in U.items():
 for w,c in d.items():
  for k,n in Counter(w).items():
   q=list(w);q.remove(k);B[k,l][tuple(q)]+=n*c;B[l,k][tuple(q)]-=n*c
B={kl:{w:c for w,c in d.items()if c}for kl,d in B.items()};B={kl:d for kl,d in B.items()if d}
test=defaultdict(lambda:defaultdict(F))
for (k,l),d in B.items():
 for w,c in d.items():test[k][tuple(sorted(w+(l,)))]-=lam[l]*c
assert all(test[k].get(t,0)==Ws[k].get(t,0)for k in set(test)|set(Ws)for t in set(test[k])|set(Ws[k]))
# exact binary parameters export
with localcontext()as cc:
 cc.prec=100
 def dc(x):return str(Decimal(x.numerator)/Decimal(x.denominator))
 (P/f'PARAM{R}.txt').write_text(' '.join(dc(x)for x in (m,r,u))+'\n')
 with open(P/f'B_TRIAD_R{R}.txt','w')as f,open(P/f'B_TRIAD_R{R}_RATIONAL.txt','w')as f2:
  n=sum(len(d)for d in B.values());f.write(str(n)+'\n');f2.write(str(n)+'\n')
  for (k,l),d in sorted(B.items()):
   for w,c in sorted(d.items()):
    t=' '.join(map(str,(k,l,len(w),*w)));f.write(t+' '+dc(c)+'\n');f2.write(t+f' {c.numerator} {c.denominator}\n')
# Build exact C_new = Vsol · W_s.
@lru_cache(None)
def V(p):
 d=defaultdict(F)
 for q in range(N):
  l=ix.get(tuple(a-b for a,b in zip(W[p],W[q])))
  if l is None or p==M.i0 or q==M.i0 or l==M.i0:continue
  cp=F(K[q]+K[l]-K[p],2);cq=F(K[p]+K[l]-K[q],2);cl=F(K[p]+K[q]-K[l],2)
  z=g*(cp-(lam[p]*cp+lam[q]*cq+lam[l]*cl)/(lam[p]+lam[q]+lam[l]))
  d[tuple(sorted((q,l)))]+=z
 return {t:c for t,c in d.items()if c}
@lru_cache(None)
def wick(t):
 if not t:return {():F(1)}
 p=t[0];z=defaultdict(F)
 for w,c in wick(t[1:]).items():z[tuple(sorted((p,)+w))]+=c
 for j,k in enumerate(t[1:],1):
  if neg(p)==k:
   for w,c in wick(t[1:j]+t[j+1:]).items():z[w]+=c*s[p]
 return dict(z)
raw=defaultdict(F)
for p,d in Ws.items():
 for t,c in d.items():
  for w,v in V(p).items():raw[tuple(sorted(t+w))]+=c*v
Q=defaultdict(F)
for t,c in raw.items():
 if c:
  for w,z in wick(t).items():Q[w]+=c*z
Q={t:c for t,c in Q.items()if c}
assert all(Q.get(tuple(sorted(neg(i)for i in t)))==c for t,c in Q.items())
ctx=(M,None,K,m,s,S2,neg,None,None)
import inspect
src=inspect.getsource(orig_residual).replace('u=Fr(5,3);r=Fr(str(PARAM[5][0]))','u=F(float(M.u));r=F(float(M.rs[0]))');gl=dict(orig_residual.__globals__);gl['F']=F;exec(src,gl);residual=gl['residual_coeff']
part=defaultdict(lambda:I(0));mean=I(0);audit=[]
for n in (2,4):
 if not any(len(t)==n for t in Q):continue
 f0,f1,RR=residual(ctx,Q,n);a0,aa0=native_norm(ctx,f0,3);a1,aa1=native_norm(ctx,f1,2);part[n+2]+=a0;part[n]+=a1
 v=defaultdict(F)
 for t,c in RR.items():
  if t:v[len(t)]+=c*c*math.prod(s[i]for i in t)*math.prod(math.factorial(n)for n in Counter(t).values())
 for k,z in v.items():part[k]+=iv.sqrt(ii(z))
 mean+=ii(RR.get((),0));audit.append([n,up(a0),up(a1),aa0,aa1])
mu=ii(Q.get((),0))-mean;sd=iv.sqrt(sum(x*x for x in part.values()))
out=dict(R=R,scope='actual calibrated passive; epsilon scales frozen g; triad current, not radial',C_new=[lo(mu-CV*sd),up(mu+CV*sd)],C_mean=[lo(mu),up(mu)],sd_upper=up(sd),Y_upper=up(EY),a=ix[c0[0]],b=ix[c0[1]],c=ix[c0[2]],audit=audit)
print(out['C_new'],out['C_mean'],out['sd_upper'],flush=True)
(P/f'TRIAD_C_R{R}.json').write_text(json.dumps(out,indent=2)+'\n')
