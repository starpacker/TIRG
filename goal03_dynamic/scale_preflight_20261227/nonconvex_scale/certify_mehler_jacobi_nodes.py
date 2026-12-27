"""Exact rational root isolation and positive Gauss-Jacobi weight enclosures.
No physical moment or camera certification claimed."""
from fractions import Fraction as F
from math import comb
from scipy.special import roots_jacobi
import json
from pathlib import Path
def choose(x,k):
 r=F(1)
 for j in range(k):r*= (x-j)/(j+1)
 return r
def poly(k,b):
 # shifted Jacobi P_k^(0,b)(2u−1)
 a=[F(0)]*(k+1)
 for j in range(k+1):
    c=F(comb(k,j))*choose(F(k)+b,k-j)
    for l in range(k-j+1):a[j+l]+=c*comb(k-j,l)*(-1)**(k-j-l)
 return a
def ev(a,x):
 y=F(0)
 for t in a[::-1]:y=y*x+t
 return y
def mul(a,b):
 l,h=a;p,q=b;v=[l*p,l*q,h*p,h*q];return min(v),max(v)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def iaev(a,x):
 y=(F(0),F(0))
 for t in a[::-1]:y=add(mul(y,x),(t,t))
 return y
def square(a):
 l,h=a
 return (F(0)if l<=0<=h else min(l*l,h*h),max(l*l,h*h))
def out(a,n=65):
 D=10**n;l,h=a
 return F(l.numerator*D//l.denominator,D), F(-((-h.numerator*D)//h.denominator),D)
def certify(p,n,m=F(7,2)):
 beta=F(p)*m/9-1;polys=[poly(k,beta)for k in range(n+1)]
 # exact orthogonality, exact norms
 for k,P in enumerate(polys):
  for l in range(k+1):
   Q=polys[l];iv=sum(a*b/(p*m+9*(i+j))for i,a in enumerate(P)for j,b in enumerate(Q))
   assert iv==(1/(p*m+18*k) if l==k else 0)
 nodes0,weights0=roots_jacobi(n,0,float(beta));u0=(nodes0+1)/2;ws=weights0*2**(-float(beta)-1)/9
 arr=[];xs=[];ww=[]
 for uc,wc in zip(u0,ws):
    l=F(float(uc))-F(1,10**11);h=F(float(uc))+F(1,10**11);P=polys[-1];a=ev(P,l);b=ev(P,h);assert 0<l<h<1 and a*b<0
    for _ in range(248):
      mid=(l+h)/2;r=ev(P,mid)
      if r==0:l=h=mid;break
      if a*r<0:h=mid;b=r
      else:l=mid;a=r
    x=out((l,h)); # rounded outward nodes
    # Christoffel formula, positive reciprocal
    total=(F(0),F(0))
    for k,Q in enumerate(polys[:-1]):
       a,b=square(iaev(Q,x));d=p*m+18*k;total=add(total,(d*a,d*b))
    w=out((1/total[1],1/total[0]),45)
    xs.append(x);ww.append(w)
    arr.append(dict(u=[str(t)for t in x],weight=[str(t)for t in w],scipy_u=float(uc),scipy_w=float(wc)))
 assert all(xs[i][1]<xs[i+1][0] for i in range(n-1))
 widths=[]
 for k in range(2*n):
    l=sum(w[0]*x[0]**k for x,w in zip(xs,ww));h=sum(w[1]*x[1]**k for x,w in zip(xs,ww));exact=1/(p*m+9*k)
    assert l<=exact<=h; widths.append(float(h-l))
 return dict(p=p,n=n,mass=str(m),beta=str(beta),orthogonality_checks=(n+1)*(n+2)//2,certified_moment_degrees=2*n,moment_max_width=max(widths),root_width=max(float(a[1]-a[0])for a in xs),weight_width=max(float(w[1]-w[0])for w in ww),nodes=arr)
if __name__=='__main__':
 out=dict(scope='exact rational quadrature nodes positive weights and moment enclosure; physical residual field evaluation and moment upper still separate',rows=[certify(3,14),certify(5,23)])
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({**out,'rows':[{k:v for k,v in r.items()if k!='nodes'}for r in out['rows']]},indent=2))
