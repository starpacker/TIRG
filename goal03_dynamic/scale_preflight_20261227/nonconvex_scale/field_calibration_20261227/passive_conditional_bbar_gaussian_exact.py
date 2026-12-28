"""Exact Gaussian moment support for frozen conditional-generator bbar controls.
Fourier Wick pair convolutions are exact integer arithmetic, no FFT. Actual
Gibbs density transfer remains separate and is not yet certified for R5.
"""
from fractions import Fraction as F
from math import factorial,lcm,prod,sqrt
from functools import lru_cache
from pathlib import Path
from collections import defaultdict
import json
from mpmath import iv
iv.dps=50;I=iv.mpf;P=Path(__file__).parent

def ivf(x): return I(x.numerator)/x.denominator
def up(x):return __import__('math').nextafter(float(x.b),float('inf'))
def keys(R):return [(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1) if 0<i*i+j*j+k*k<=R*R]
def gram_setup(R,s):
 W=keys(R);N=len(W);L=4*R+1;shift=2*R
 ix=[[((a[0]+b[0]+shift)*L+(a[1]+b[1]+shift))*L+(a[2]+b[2]+shift)for b in W]for a in W]
 @lru_cache(None)
 def conv(a,b):
  da=lcm(*(q.denominator for q in a));db=lcm(*(q.denominator for q in b));A=[int(z*da)for z in a];B=[int(z*db)for z in b];out=[0]*(L**3)
  for aa,ii in zip(A,ix):
   if aa:
    for bb,j in zip(B,ii):
     if bb:out[j]+=aa*bb
  return out,da*db
 def integral(arr):
  if len(arr)==3:
   a,b,c=arr;v,d=conv(a,b);m=(L**3-1)
   return sum(F(v[m-((k[0]+shift)*L+(k[1]+shift))*L-(k[2]+shift)],d)*z for k,z in zip(W,c))
  if len(arr)==4:
   a,b,c,e=arr;v,d=conv(a,b);z,q=conv(c,e)
   return F(sum(x*y for x,y in zip(v,z[::-1])),d*q)
  raise ValueError
 def cross(c,d,n):
  cd=tuple(a*b*v for a,b,v in zip(c,d,s));cs=tuple(a*b for a,b in zip(c,s));ds=tuple(a*b for a,b in zip(d,s))
  a=integral([cd]+[s]*(n-1));b=integral([cs,ds]+[s]*(n-2))
  ans=factorial(n-1)*(a+(n-1)*b)
  return ans
 return cross

def toy():
 # direct discrete mode enumeration independent from pair sum.
 R=1;W=keys(R);s=tuple(F(i+1,10)for i in range(len(W)));s=tuple((s[i]+s[len(W)-1-i])/2 for i in range(len(W)))
 c=tuple(F(sum(q*q for q in k))for k in W);d=tuple(F(2)for _ in W)
 cross=gram_setup(R,s)
 import itertools
 for n in (3,4):
  z=F(0)
  for t in itertools.product(range(len(W)),repeat=n):
   if any(sum(W[i][j]for i in t)for j in range(3)):continue
   a=sum(c[i]for i in t)/n;b=sum(d[i]for i in t)/n
   z+=factorial(n)*a*b*prod(s[i]for i in t)
  assert z==cross(c,d,n)
 return True

def x_wick(n,j,v):
 if n<j or (n-j)%2:return F(0)
 p=(n-j)//2
 return F(factorial(n),2**p*factorial(p)*factorial(j))*v**p
def make_chaos(R,c,d,m,w,g,r,u):
 W=keys(R);K=[9*sum(x*x for x in k)for k in W];s=tuple(1/(F(k)+m)for k in K);S=sum(s);C0=sum(a*b for a,b in zip(c,s));C1=sum(a*b for a,b in zip(d,s))
 # scalar W0 polynomial, q2 vectors, cubic and quartic weight vectors.
 scalar={0:-w[0]+g*sum(k*v for k,v in zip(K,s))+2*sum(c)-2*sum(a*(k+r)*v for a,k,v in zip(c,K,s))-u*C0*S,
         2:-w[1]+2*sum(d)-2*sum(a*(k+r)*v for a,k,v in zip(d,K,s))-u*C0-u*C1*S,
         4:-w[2]-u*C1}
 q2={0:tuple(g*k-2*a*(k+r)-u*S*a-u*C0 for a,k in zip(c,K)),
     2:tuple(-2*b*(k+r)-u*a-u*S*b-u*C1 for a,b,k in zip(c,d,K)),
     4:tuple(-u*b for b in d)}
 q3={1:tuple(-u*a for a in c),3:tuple(-u*a for a in d)}
 q4={0:tuple(-u*a/3 for a in c),2:tuple(-u*a/3 for a in d)}
 cross=gram_setup(R,s)
 def norm_parts(mult):
  out=defaultdict(F)
  for n,coef in ((0,scalar),(2,q2),(3,q3),(4,q4)):
   for j in range(max(coef)+mult+1):
    # reduce monomial x^k (or x*x^k) to real Wick.
    fac={k:x_wick(k+mult,j,1/m)for k in coef}
    if not any(fac.values()):continue
    if n==0:
     norm=sum(fac[k]*v for k,v in coef.items())**2
    else:
     z=tuple(sum(fac[k]*v[i]for k,v in coef.items())for i in range(len(W)))
     if n==2:norm=2*sum(a*a*b*b for a,b in zip(z,s))
     else:norm=cross(z,z,n)
    assert norm>=0
    out[j+n]+=norm*factorial(j)/m**j
  return dict(out)
 return norm_parts(0),norm_parts(1)
def main(R,m):
 from passive_conditional_bbar_control import FieldStrang,PARAM,H
 M=FieldStrang(R,PARAM[R][0],0,H).model;g=F(float(M.g));r=F(str(PARAM[R][0]));u=F(R,3)
 j=json.loads((P/f'R{R}_PASSIVE_CONDITIONAL_BBAR_CONTROL.json').read_text())
 ex=json.loads((P/f'R{R}_PASSIVE_TWO_SCALE_GAP_CERTIFICATE.json').read_text())['exact'];B0=F(ex['cross_B0']);B1=F(ex['cross_B1'])
 ks=sorted(set(9*sum(t*t for t in p)for p in keys(R)));ix={k:i for i,k in enumerate(ks)};rows=[]
 for row in j['roots']:
  if row['config']!='energy' or row['reg']!=.0001:continue
  co=[F(float(z))for z in row['control_coeff']];w=[F(float(z))for z in row['w_coeff']]
  c=tuple(co[ix[9*sum(t*t for t in p)]]for p in keys(R));d=tuple(co[len(ks)+ix[9*sum(t*t for t in p)]]for p in keys(R))
  n0,n1=make_chaos(R,c,d,m,w,g,r,u)
  def hc(a):return sum(iv.sqrt(ivf(v))*iv.sqrt(I(3)**n)for n,v in a.items())
  L2=iv.sqrt(ivf(B0*sum(n0.values())+B1*sum(n1.values())))
  L4=iv.sqrt(ivf(B0)*hc(n0)**2+ivf(B1)*hc(n1)**2)
  ans=dict(held=row['held'],m=str(m),gaussian_weighted_RMS_upper=up(L2),gaussian_weighted_L4_envelope=up(L4),qmc_Jensen_bound_display=row['conditional_center_bound_display'],norm2_by_chaos_P={str(n):up(ivf(v))for n,v in n0.items()},norm2_by_chaos_xP={str(n):up(ivf(v))for n,v in n1.items()},reference_g_binary_rational=str(g))
  rows.append(ans);print(R,ans,flush=True)
 (P/f'R{R}_PASSIVE_CONDITIONAL_BBAR_GAUSSIAN_EXACT.json').write_text(json.dumps(dict(scope='exact rational Gaussian control polynomial moments and directed HC envelope; no true Gibbs transfer claimed',R=R,toy_direct_enumeration=toy(),rows=rows),indent=2)+'\n')
if __name__=='__main__':
 for R in (3,4,5):main(R,F(29,10))
