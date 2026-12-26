"""Exact-rational hidden interacting-chain control: parity lift + quadratic residual.
Synthetic development calibration only. No coupling to TIRG acceptance data.
"""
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
rows=[]
for g in [F(1,5),F(1,10),F(1,20),F(1,50)]:
 phi={y:g*g*(v[2]-pc[y[::-1]][2])/(2*v[0])for y,v in pc.items()}
 L=F();J=F();KL=mp.mpf(0);tail=F();KLlo=F();KLhi=F()
 for y,v in pc.items():
  p,q=get(v,g),get(pc[y[::-1]],g);m=(p+q)/2;a=(p-q)/2
  L+=2*a*phi[y]-m*phi[y]**2;J+=a*a/m
  KL+=mpf(p)*mp.log(mpf(p/q));xx=a/m;assert abs(xx)<1
  tail+=F(2,3)*m*xx**4/(1-xx**2)
  part=2*m*sum(xx**(2*k)/F(2*k-1) for k in range(1,5))
  KLlo+=part;KLhi+=part+2*m*xx**10/(9*(1-xx**2))
 fees={}
 for ev in [False,True]:
  res=F()
  for x,v in coeff.items():
   w=coeff[x[::-1]];p,q=get(v,g,ev),get(w,g,ev);a=(p-q)/2;m=(p+q)/2
   y=tuple(i//2 for i in x);a0=g*g*(v[2]-w[2])/2
   r=a-a0-phi[y]*(m-v[0]);res+=r*r/m
  assert J-L<=res and L<=J
  lo=2*L;hi=2*(L+res)+tail
  assert lo<=KLlo and KLhi<=hi
  fees['sign_lift' if ev else 'plain']={'residual':float(res),'KL_interval':[float(lo),float(hi)],'ratio':float(hi/lo)}
 row={'g':float(g),'exact_KL_diagnostic':float(KL),'KL_rational_series_interval':[float(KLlo),float(KLhi)],'exact_J':float(J),'lower_J':float(L),'projected_residual_exact':float(J-L),'fees':fees}
 rows.append(row);print(row,flush=True)
Path('finite_parity.json').write_text(json.dumps({'scope':'Synthetic interacting hidden six-state Markov chain, exact rational residual, tail and convergent series KL enclosure; ordinary display decimals (calibration only)','rows':rows},indent=2)+'\n')
