"""Exact rational upper for the degree13 score-product contribution on one time cell.
Inputs: outward R0 sector hist blocks and outward static drift score sector hist.
"""
from physical_quartic_batch_tangent import M,K,N
from fractions import Fraction as F
from decimal import Decimal as D
from math import comb,factorial,isqrt
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
Q=10**30
def up(x):
    x=F(x);assert x>=0;return F(isqrt(x.numerator*Q*Q//x.denominator)+1,Q)if x else F(0)
def pad(x):
    x=F(x);assert x>=0;return x*(1+F(1,10**15))+F(1,10**30)if x else F(0)
def read(paths):
    H=defaultdict(lambda:defaultdict(F))
    for p in paths:
       z=json.loads(p.read_text(),parse_float=D)
       for row in z['rows']:
          n,r=row['rank'],row['contract']
          for *k,x in row['hist']:
             k=tuple(k);a=pad(x);H[n,r][k]+=a
    # full symmetric tensor has total momentum zero, complementary momentum sign.
    for n,r in list(H):
       if n-r!=r:H[n,n-r]={tuple(-x for x in k):a for k,a in H[n,r].items()}
    return H
def enc(w):
 a=1
 for k in sorted(w):a=(a<<7)|int(k)
 return a
def dec(a):
 w=[]
 while a>1:w.append(a&127);a>>=7
 return tuple(w[::-1])
def rev(a):return enc([N-1-i for i in dec(a)])
def mom(a):return tuple(sum(int(M.keys[i][j])for i in dec(a))for j in range(3))
def read_tuple(paths):
 H=defaultdict(lambda:defaultdict(F))
 for p in paths:
    z=json.loads(p.read_text(),parse_float=D)
    for row in z['tuple_rows']:
       n,r=row['rank'],row['contract']
       for a,x in row['hist']:H[n,r][int(a)]+=pad(x)
 return H
def run(l,h,n,prefix):
    paths=[here/f'{prefix}_block{i}.json'for i in range(n)]
    for i,p in enumerate(paths):
       z=json.loads(p.read_text(),parse_float=D);assert z['blocks']==n and z['block']==i
       # Floating t display is informational: exact time cell verified by the generated input receipt.
       assert abs(F(z['tlo'])-l)<F(1,10**15)and abs(F(z['thi'])-h)<F(1,10**15)
    R=read(paths);Rt=read_tuple(paths);D0=read([here/'canonical_score_drift_momentum_outward.json'])
    Dt=read_tuple([here/'canonical_score_drift_tuple_outward.json']);Dt={key:{a:x*h*h/4 for a,x in v.items()}for key,v in Dt.items()}
    D0={key:{p:a*h*h/4 for p,a in v.items()}for key,v in D0.items()}
    V=[F(2,2*int(k)+3)for k in K];cc=F(206,5);mean=sum((F(int(k))-cc/2)*v for k,v in zip(K,V))-cc
    Jmt=defaultdict(lambda:defaultdict(F));Jmt[1,1][enc([N//2])]=h/2*mean**2
    Jm={(1,0):{(0,0,0):h/2*mean**2},(1,1):{(0,0,0):h/2*mean**2},(3,0):defaultdict(F),(3,1):defaultdict(F)}
    for i,a in enumerate(M.keys):
       for j,b in enumerate(M.keys):
          k=M.idx.get(tuple(a+b),None)
          if k is None:continue
          c=(F(int(K[i]+K[j]-K[k]))-cc)/2;w=h*c*c*V[i]*V[j]
          Jm[3,0][(0,0,0)]+=w
          for p in (a,b,-M.keys[k]):Jm[3,1][tuple(map(int,p))]+=w/3
          word=(i,j,N-1-k)
          for rr in [1,2,3]:
             f=w/comb(3,rr)
             for ids in combinations(range(3),rr):Jmt[3,rr][enc([word[x]for x in ids])]+=f
    Jm[3,2]={tuple(-x for x in p):a for p,a in Jm[3,1].items()};Jm[3,3]=Jm[3,0]
    J={}
    for key in D0.keys()|Jm.keys():
       a,b=D0.get(key,{}),Jm.get(key,{})
       J[key]={p:(up(a.get(p,0))+up(b.get(p,0)))**2 for p in a.keys()|b.keys()}
    Jt={}
    for key in Dt.keys()|Jmt.keys():
       a,b=Dt.get(key,{}),Jmt.get(key,{})
       Jt[key]={p:(up(a.get(p,0))+up(b.get(p,0)))**2 for p in a.keys()|b.keys()}
    Rtot={n:sum(R[n,0].values(),F(0))for n in range(0,9,2)};Jtot={k:sum(J[k,0].values(),F(0))for k in [1,3,5]}
    Z=[F(0)]*14;Zold=[F(0)]*14;rows=[]
    for n,A in Rtot.items():
       if not A:continue
       for k,B in Jtot.items():
          P=[];Pmom=[]
          for r in range(min(n,k)+1):
             if not r:P.append(A*B);Pmom.append(A*B);continue
             a,b=R[n,r],J[k,r];bound=min(A*B,sum((x*b.get(tuple(-y for y in p),0)for p,x in a.items()),F(0)));Pmom.append(bound)
             if k<=3 and r<=3:
                aa,bb=Rt[n,r],Jt[k,r];sums=defaultdict(F)
                for u,x in aa.items():
                   y=bb.get(rev(u),0)
                   if x and y:sums[mom(u)]+=up(x*y)
                bound=min(bound,sum((x*x for x in sums.values()),F(0)))
             P.append(bound)
          Z[n+k]+=up(sum(comb(n,r)*comb(k,r)*x for r,x in enumerate(P)))
          for r,x in enumerate(P):
             o=n+k-2*r;c=F(factorial(r)*comb(n,r)*comb(k,r))*up(F(factorial(o),factorial(n)*factorial(k)))
             Zold[o]+=c*up(A*B)
             if r:Z[o]+=c*up(x)
          rows.append(dict(n=n,k=k,contraction_fractions_display=[float(x/(A*B))for x in P],momentum_before_tuple=[float(x/(A*B))for x in Pmom]))
    norm=up(sum(x*x for x in Z));generic=up(sum(x*x for x in Zold))
    db=json.loads((here/'certify_passive_score_product_transfer.json').read_text())
    fac=F(min((x for x in db['rows']if int(x['degree'])==13 and F(x['T'])>=h),key=lambda x:F(x['T']))['L2_transfer_upper'])
    fee=(h-l)*fac*norm
    out=dict(scope='strict Gaussian tuple-refined score product for full-orbit scalar pairing, one time cell; R1 separate',l=str(l),h=str(h),t13_factor=str(fac),R0_hist_RMS_upper=str(up(sum(Rtot.values()))),gaussian_product_RMS_upper=str(norm),gaussian_product_RMS_display=float(norm),generic_RMS_upper_display=float(generic),physical_product_contribution_upper=str(fee),physical_product_contribution_display=float(fee),rows=rows)
    (here/f'{prefix}_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k!='rows'},flush=True)
if __name__=='__main__':run(F(sys.argv[1]),F(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
