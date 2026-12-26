"""Synthetic exact rational paired ratio calibration (not a physical scale experiment)."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import mpmath as mp
import json
from pathlib import Path
mp.mp.dps=65
# 3 visible x 2 hidden states. Both transition factors depend on visible+hidden and next state.
C=[[2,-1,-1],[-1,1,0],[-1,0,1]]
D=[[2,1,-1],[1,-1,2],[-1,2,0]]
A=[[1,2,0],[-2,-1,1],[1,-1,-1]] # column sums zero
B=[[2,-1,-1],[0,1,-1],[-1,2,-1]] # row sums zero; not A transpose or negative transpose
sg=[1,-1]*3
P0=[[F(1,6)+F(C[i//2][j//2],50)+F(sg[i]*sg[j]*D[i//2][j//2],70)for j in range(6)]for i in range(6)]
M=[[F(sg[j]*A[i//2][j//2]+sg[i]*B[i//2][j//2],20)for j in range(6)]for i in range(6)]
assert all(sum(r)==1 for r in P0) and all(sum(r)==0 for r in M)
assert all(sum(r)==0 for r in zip(*M))
assert all(P0[i][j]==P0[j][i]==P0[i^1][j^1] and M[i][j]==-M[i^1][j^1] for i in range(6)for j in range(6))
assert all(P0[i][j]>abs(M[i][j])*F(1,5) for i in range(6)for j in range(6))
# coefficients in active drive for five frames, exact rational, uniform stationary law.
coeff={}; pc=defaultdict(lambda:[F()]*5)
for x in product(range(6),repeat=5):
 v=[F(1,6)]
 for i,j in zip(x,x[1:]):
  w=[F()]*(len(v)+1)
  for k,y in enumerate(v):w[k]+=y*P0[i][j];w[k+1]+=y*M[i][j]
  v=w
 coeff[x]=v;y=tuple(i//2 for i in x)
 for k,z in enumerate(v):pc[y][k]+=z
assert all(v[1]==v[3]==0 for v in pc.values())
assert any(v[2]!=pc[y[::-1]][2] for y,v in pc.items()),'A has no second-order arrow'
assert [sum(v[k]for v in coeff.values())for k in range(5)]==[1,0,0,0,0]
def mpf(x):return mp.mpf(x.numerator)/x.denominator
def get(c,g,even=False):return sum(c[k]*g**k for k in range(0,5,2 if even else 1))
from math import isqrt
def upper_sqrt(x,scale=10**36):
 assert x>=0
 n=(x.numerator*scale**2+x.denominator-1)//x.denominator
 a=isqrt(n);return F(a+(a*a<n),scale)
def low_sqrt(x,scale=10**36):
 return F(isqrt(x.numerator*scale**2//x.denominator),scale)
U=10**48
def down(x):return F(x.numerator*U//x.denominator,U)
def up(x):return -down(-x)
def price(p,q,K=8):
 m=(p+q)/2;a=(p-q)/2;x=(a/m)**2
 low=2/m*sum(x**k/F(2*k+1)for k in range(K))
 return low,low+2/m*x**K/(F(2*K+1)*(1-x))
def val(x,g,even):return get(coeff[x],g,even)
def camera(x,C):return tuple((i//2 if C=='A'else i%3)for i in x)
def dist(g,C,even):
 pts={}
 for x in coeff:
  p,q=val(x,g,even),val(x[::-1],g,even)
  pts[x]=(p,q)
 vis=defaultdict(lambda:[F(),F()])
 for x,(p,q) in pts.items():
  y=camera(x,C);vis[y][0]+=p;vis[y][1]+=q
 return pts,vis
def report(g1,g2,C):
 even=C=='A';order=2 if even else 1;c=(g2/g1)**order
 H1,V1=dist(g1,C,even);H2,V2=dist(g2,C,even)
 def KL(dist):
  lo=hi=F()
  for p,q in dist.values():
   a=(p-q)/2;l,u=price(p,q)
   lo+=down(a*a*l);hi+=up(a*a*u)
  return lo,hi
 I1=KL(V1);I2=KL(V2)
 full1=KL(H1);full2=KL(H2)
 # lower from leading visible score, not exact KL or full posterior
 coef_vis=defaultdict(F);base_vis=defaultdict(F)
 for x,v in coeff.items():
  y=camera(x,C);coef_vis[y]+=(v[order]-coeff[x[::-1]][order])/2;base_vis[y]+=v[0]
 L=F()
 for y,(p,q) in V1.items():
  a=(p-q)/2;m=(p+q)/2;phi=g1**order*coef_vis[y]/base_vis[y]
  L+=2*(2*a*phi-m*phi*phi)
 assert 0<L<=I1[0]
 # full shared-coordinate denominator ratio, uniform in t
 rlo=min(p2/p1 for x,(p1,q1) in H1.items() for p2,q2 in [H2[x]]);rlo=min(rlo,min(H2[x][1]/q for x,(p,q) in H1.items()))
 rhi=max(p2/p1 for x,(p1,q1) in H1.items() for p2,q2 in [H2[x]]);rhi=max(rhi,max(H2[x][1]/q for x,(p,q) in H1.items()))
 delta=max(upper_sqrt(1/rlo)-1,1-low_sqrt(1/rhi))
 D=F();Dvis=F()
 for x,(p,q) in H1.items():
  p2,q2=H2[x];d=(p2-q2-c*(p-q))/2
  D+=up(d*d*price(p2,q2)[1])
 for y,(p,q) in V1.items():
  p2,q2=V2[y];d=(p2-q2-c*(p-q))/2
  Dvis+=up(d*d*price(p2,q2)[1])
 assert Dvis<=D
 eps=upper_sqrt(D/L)+c*delta
 ratio=(max(F(),c-eps)**2,(c+eps)**2)
 assert ratio[0]<=I2[0]/I1[1] and ratio[1]>=I2[1]/I1[0]
 # single-law only, using same visible witness at second scale
 L2=F()
 for y,(p,q) in V2.items():
  a=(p-q)/2;m=(p+q)/2;phi=g2**order*coef_vis[y]/base_vis[y]
  L2+=2*(2*a*phi-m*phi*phi)
 assert 0<L2<=I2[0]
 out=dict(camera=C,g1=str(g1),g2=str(g2),c=float(c),I1=float(I1[0]),I2=float(I2[0]),witness_lower=float(L),full_upper=float(full1[1]),denominator_ratio=[float(rlo),float(rhi)],delta=float(delta),signed_difference_fee=float(D),root_relative_difference=float(upper_sqrt(D/L)),paired_ratio=[float(x)for x in ratio],exact_ratio=[float(I2[0]/I1[1]),float(I2[1]/I1[0])],independent_ratio=[float(L2/full1[1]),float(full2[1]/L)],rational_ratios={'paired_ratio':[str(down(ratio[0])),str(up(ratio[1]))],'exact_ratio':[str(down(I2[0]/I1[1])),str(up(I2[1]/I1[0]))],'independent_ratio':[str(down(L2/full1[1])),str(up(full2[1]/L))]})
 return out
def log_bounds(x):
 assert x>0
 k=0
 while x>=2:x/=2;k+=1
 while x<1:x*=2;k-=1
 def atanhlog(y):
  a=sum(2*y**(2*j+1)/F(2*j+1)for j in range(40))
  b=a+2*y**81/(81*(1-y*y))
  return a,b
 l,u=atanhlog((x-1)/(x+1));l2,u2=atanhlog(F(1,3))
 return (down(l+k*(l2 if k>=0 else u2)),up(u+k*(u2 if k>=0 else l2)))
def contrast_bounds(a,b):
 al,ah=map(F,a);bl,bh=map(F,b)
 return (log_bounds(al)[0]-2*log_bounds(bh)[1],log_bounds(ah)[1]-2*log_bounds(bl)[0])
rows=[]
for g1,g2 in [(F(1,50),F(1,40)),(F(1,50),F(1,25)),(F(1,100),F(1,80))]:
 A=report(g1,g2,'A');B=report(g1,g2,'B')
 def contrast(A,B,field):
  a=A[field];b=B[field]
  return [float(mp.log(a[0])-2*mp.log(b[1])),float(mp.log(a[1])-2*mp.log(b[0]))]
 row=dict(A=A,B=B,paired_R=contrast(A,B,'paired_ratio'),independent_R=contrast(A,B,'independent_ratio'),exact_R=contrast(A,B,'exact_ratio'))
 row['rational_R']={k:[str(x)for x in contrast_bounds(A['rational_ratios'][k],B['rational_ratios'][k])]for k in ('paired_ratio','independent_ratio','exact_ratio')}
 assert F(row['rational_R']['paired_ratio'][0])<=F(row['rational_R']['exact_ratio'][0])<=F(row['rational_R']['exact_ratio'][1])<=F(row['rational_R']['paired_ratio'][1])
 print({k:v for k,v in row.items()if k not in ('A','B')},flush=True);rows.append(row)
Path('paired_ratio.json').write_text(json.dumps(dict(scope='Synthetic six-state interacting chain with two observation maps and exact rational KL series, not physical ξ or original camera',rows=rows),indent=2)+'\n')
