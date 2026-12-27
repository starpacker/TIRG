"""Partial hide zero-mode, common candidate fair signs at actual source.
Uses existing protected static edge gate derivative and source tail.
No samples, no full movie claims.
"""
from pathlib import Path
from functools import cache
from scipy.special import ndtri
from math import factorial,comb
from collections import defaultdict
from fractions import Fraction as Fr
from mpmath.libmp import to_rational
def frac(x,b=True):return Fr(*to_rational(x._mpi_[1 if b else 0]))
def rr(x):return R(x.numerator)/x.denominator
import sys
assert len(sys.argv)==2
# Reuse audited actual source force-tail integration.
src=Path(__file__).with_name('mh_same_source_common_candidate_price.py')
ns={'__file__':str(src)}
exec(compile(src.read_text().split('from math import prod')[0],str(src),'exec'),ns)
R=ns['R'];iv=ns['iv'];sqrt=iv.sqrt;up=ns['up'];h=ns['h'];g=ns['g'];ptrue=ns['ptrue'];ev=ns['ev'];tv=ns['tv'];grid=ns['grid'];far=ns['far']
W=ns['ns']['W'];Q=ns['ns']['Q'];gam={k:1/(R(Q[k])+R('.6'))for k in W};z=(0,0,0)
iv.dps=55
def cosh(x):return (iv.exp(x)+iv.exp(-x))/2
def sinh(x):return (iv.exp(x)-iv.exp(-x))/2
def pos(x):return max(R(0).b,x.b)
@cache
def tailQ(zfrac):
 x=rr(zfrac);assert 0<=x<=6
 # Integral Taylor alternating remainder (terms monotonically decrease after k>18).
 total=sum((-1)**j*x**(2*j+1)/(2**j*factorial(j)*(2*j+1))for j in range(100))
 err=x**201/(2**100*factorial(100)*201)
 # final j=99 odd; next positive, integral lies between sum and sum+err.
 return R('.5')-(total+iv.mpf([0,err.b]))/sqrt(2*iv.pi)
def Qn(x):
 # convert exact interval endpoints separately and exploit monotonicity
 if x<0:return 1-Qn(-x)
 lo=tailQ(frac(x,True));hi=tailQ(frac(x,False))
 return iv.mpf([lo.a,hi.b])
def qpair(z,s,k):
 # tail E[e^{k sqrt(s)Z}] = exp(k²s/2)*(Q(z-k√s)+Q(z+k√s))
 x=k*sqrt(s);return Qn(z-x)+Qn(z+x)
# Tail standard Gaussian upper energy; interval q calculations at point endpoints
@cache
def ABtail(sfrac,zfrac,delta_str):
 s=rr(sfrac);z=rr(zfrac);delta=R(delta_str)
 q0=2*Qn(z);q1=qpair(z,s,1);q2=qpair(z,s,2)
 aa=R('.5')*(iv.exp(s)*q2+iv.exp(-s)*q0)-2*q1+q0
 bb=R('.5')*(iv.exp(s)*q2-iv.exp(-s)*q0)
 return pos(aa+delta*(1-iv.exp(-s/2))**2),pos(bb)
# Fixed nonzero force vector second/fourth/eighth moment via Wick trace.
# Sum A_i² diagonal in complex Fourier basis; Cov F diagonal across real modes.
eig=defaultdict(lambda:R(0));vv=defaultdict(lambda:R(0))
for i in W:
 for j in W:
  k=tuple(a+b for a,b in zip(i,j))
  if k in Q and k!=z:
    v=(R('.18')*sum(a*b for a,b in zip(i,j)))**2*gam[i]*gam[j]
    eig[i]+=v;vv[k]+=2*v
mean=sum(vv.values());cov2=sum(v*v for v in vv.values());t2=sum(v*v for v in eig.values())
assert abs(sum(eig.values())*2-mean)<R('1e-45')
var2=32*t2;var4=2*cov2+16*t2
Y2=mean**2+var2+var4
def chaos4(q):return (R(sum((factorial(r)*comb(q,r)**2)**2*factorial(2*q-2*r)for r in range(q+1)))/(factorial(q)**2))**R('.25')
Y4root=mean+chaos4(2)*sqrt(var2)+chaos4(4)*sqrt(var4)
M2=R('2.74')*Y2*(16*h)**2;M4=R('2.74')*Y4root**4*(16*h)**4
print('nonzero f Gaussian E norm²',up(mean,12),'Y variance parts',up(var2,12),up(var4,12),'Y L4',up(Y4root,12),'D_W²/⁴ passive',up(M2,12),up(M4,12))
# For each cap, direct all-nonzero proposal KL. Tail paid exactly once.
suffix=[R(0)]*len(grid)
for i in range(len(grid)-2,-1,-1):
 suffix[i]=suffix[i+1]+(g(grid[i+1])-g(grid[i]))*ptrue(grid[i])
def tailfee(j):
 cap=R(j)/100
 return (g(cap)*ptrue(cap)+suffix[j-20]+far).b
def direct(j):
 cap=R(j)/100
 return ((M2+ev*sqrt(M4)+cap**2*tv)*g(cap)/cap**2).b
# Gate derivative in zero physical coordinate from old protected passive edge.
# Conditional high-dimensional proposal given its 122 nonzero coordinates:
# E Var_Z alpha <= 2h E |partial_{y0} alpha|², by Poincare.
Gvar=2*h*R('.119306489560')**2
print('zero Gaussian gate conditional variance passive mean upper',up(Gvar,15))
# exact numerically protected tail moments on |T|>K for cosh²/sinh² coefficient,
# dropping e^{-sW} <=1; integrate all remaining coordinates and cap force split.
def calc_cap(j,delta0,K0,parts=16):
 cap=R(j)/100;s=cap/32;delta=R(delta0);K=R(K0)
 zz=R(int(ndtri(1-float(delta0)/2)*10**6)-2)/10**6
 assert 2*Qn(zz)>delta
 small=R(0);middle=R(0);tail=R(0)
 for i in range(1,parts+1):
    s0=s*i/parts;sw=s*(parts+1-i)/parts
    # include s0=0 in first interval; all monotone on caps
    aa,bb=ABtail(frac(s0,True),frac(zz,False),delta0)
    # A,B are independent of T; integrate square via L² Minkowski.
    C2=(iv.exp(2*sw)+1)/2;S2=(iv.exp(2*sw)-1)/2
    x=(sqrt(C2*aa)+sqrt(S2*bb))**2/(1-delta)
    small=max(small,x.b)
    vA=cosh(s0)-1;vB=sinh(s0)
    m=cosh(sqrt(sw)*K)**2*vA+sinh(sqrt(sw)*K)**2*vB
    middle=max(middle,m.b)
    QT=2*Qn(K);qp=qpair(K,sw,2)
    tt=(iv.exp(2*sw)*qp+QT)/2*vA+(iv.exp(2*sw)*qp-QT)/2*vB
    tail=max(tail,tt.b)
 # Passive source actual zero-hidden chi² bound on D<=cap
 B=min((small+middle*Gvar/(delta*(1-delta))+tail).b,(cosh(s)-1).b)
 # bounded payoff under true source even-density radius and tail, with cap.
 U=cosh(s)-1
 true=min((B+ev*sqrt(B*U)+tv*U).b,U.b)
 hidden=iv.exp(s/2)*true/2
 return (hidden.b,small,middle,tail,B,true)
for j in (20,22,25,30,35,40):
 best=None
 for delta in ('.0005','.001','.002','.003','.005','.008','.012','.02'):
  for K in ('3','3.5','4','4.5'):
   x=calc_cap(j,delta,K)
   if best is None or x[0]<best[0][0]:best=(x,delta,K)
 x,delta,K=best
 total=x[0]+direct(j)+tailfee(j)
 print('cap',j/100,'delta',delta,'K',K,'hidden true KL micro',up(x[0]*10**6,10),'direct nonzero',up(direct(j)*10**6,10),'true tail',up(tailfee(j)*10**6,10),'TOTAL',up(total*10**6,10),'passive hidden chi',up(x[4],15))
