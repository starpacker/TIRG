"""Gaussian rank-product contraction bound via total momentum sectors. Numerical screen.
Avoid explicit rank-(n+k) tensor by exact zero-contraction symmetrization identity.
"""
from physical_quartic_batch_tangent import M,K,N
from math import comb,factorial,sqrt
from collections import defaultdict
from itertools import combinations
from fractions import Fraction as F
from pathlib import Path
import numpy as np,json
here=Path(__file__).resolve().parent
def read(f):
    z=json.loads((here/f).read_text());H={}
    for row in z['rows']:
       n,r=row['rank'],row['contract'];a={tuple(k[:3]):max(0.,k[3])for k in row['hist']}
       H[n,r]=a;H[n,n-r]={tuple(-x for x in k):x for k,x in a.items()}
    return H
def run(t=.013):
 R=read('canonical_backward_momentum_hist_013.json');D=read('canonical_score_drift_momentum.json')
 for key,d in D.items():
    for p,a in d.items():d[p]=a*t*t/4
 V=1/(K+1.5);cc=41.2;mean=np.dot(K-cc/2,V)-cc
 Jm={(1,0):{(0,0,0):t/2*mean*mean},(1,1):{(0,0,0):t/2*mean*mean},(3,0):defaultdict(float),(3,1):defaultdict(float)}
 for i,a in enumerate(M.keys):
    for j,b in enumerate(M.keys):
       k=M.idx.get(tuple(a+b),None)
       if k is None:continue
       c=(K[i]+K[j]-K[k]-cc)/2;w=t*c*c*V[i]*V[j]
       Jm[3,0][(0,0,0)]+=w
       for p in [a,b,-M.keys[k]]:Jm[3,1][tuple(p)]+=w/3
 Jm[3,2]={tuple(-x for x in p):a for p,a in Jm[3,1].items()};Jm[3,3]=Jm[3,0]
 J={}
 for key in D.keys()|Jm.keys():
    a,b=D.get(key,{}),Jm.get(key,{})
    J[key]={p:(sqrt(a.get(p,0.))+sqrt(b.get(p,0.)))**2 for p in a.keys()|b.keys()}
 # norm-square mass hist totals represent the contraction slots' total momentum.
 Rtot={n:sum(R[n,0].values())for n in range(0,9,2)};Jtot={k:sum(J[k,0].values())for k in [1,3,5]}
 Z=np.zeros(14);Zold=np.zeros(14);rows=[]
 for n,A in Rtot.items():
    if not A:continue
    for k,B in Jtot.items():
       P=[]
       for r in range(min(n,k)+1):
          if r==0:P.append(A*B);continue
          a,b=R[n,r],J[k,r];P.append(min(A*B,sum(x*b.get(tuple(-y for y in p),0.)for p,x in a.items())))
       # Exact norm of symmetrized zero-contraction product: swap r slots and count pairs.
       a=sqrt(sum(comb(n,r)*comb(k,r)*x for r,x in enumerate(P)));Z[n+k]+=a
       for r,x in enumerate(P):
          l=n+k-2*r;c=factorial(r)*comb(n,r)*comb(k,r)*sqrt(factorial(l)/(factorial(n)*factorial(k)))
          Zold[l]+=c*sqrt(A*B)
          if r:Z[l]+=c*sqrt(x)
       rows.append(dict(n=n,k=k,contraction_fractions=[x/(A*B)for x in P]))
 out=dict(scope='numeric momentum-block Wick product upper, not outward covariance certificate',t=t,R0_RMS=sqrt(sum(Rtot.values())),score_RMS_bound=sqrt(sum(Jtot.values())),momentum_product_RMS_upper=float(np.linalg.norm(Z)),generic_RMS_upper=float(np.linalg.norm(Zold)),rows=rows)
 (here/'canonical_score_momentum_product_screen.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
