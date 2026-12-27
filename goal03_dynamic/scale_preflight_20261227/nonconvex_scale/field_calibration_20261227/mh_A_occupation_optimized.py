"""A actual upper numerical candidate search and protected rational verifier.
No acquisition. Optimize existing support, clock capacities, and slope."""
import sys,math
from pathlib import Path
import numpy as np
from scipy.optimize import differential_evolution
from fractions import Fraction as F
assert len(sys.argv)==2
root=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root/'mix'));import support as s
oc=s.oc;price=s.price;R=s.R;iv=s.iv
oc.atom.d,oc.atom.n,oc.atom.g,oc.atom.m=map(F,('.6254','.36216','10.35504','1.66871'))
# Exact original resolvent checker rerun before using changed price.
oc.atom.check()
cost=float(oc.atom.costs('A'))
r=np.r_[np.geomspace(1e-5,.04,180),np.linspace(.04,.999999,1400),1-1e-10]
p=1+r;q=1-r;C=float(oc.C);ss=2*C
fee=np.array([float(v)for v in oc.fee]);clocks=np.array([float(v)for v in oc.clocks]);c=2.75;z=math.exp(c)
loss=np.minimum(r*np.log((1+r)/(1-r)),c*r)
Hc=6.1880776358e-6;integ=5.5706844912e-6
def bill(ch,layers):
  ch=np.maximum(ch,0);v=np.zeros_like(ch)
  for l,b in zip(layers,fee):
     r0=np.minimum(l,ch);v+=r0*b;ch-=r0
  return v
def params(x):
 U,W=x[:2];layers=np.array(x[2:]);hh=(U+U*U/(4*C))/2
 if layers.sum()>=hh:return None
 layers=np.r_[layers,hh-layers.sum()]
 a,b=1+U/ss,1-W/ss
 def offer(X,Y):
  X=np.clip(X,1,a);Y=np.clip(Y,b,1)
  ch=ss*(X*X+Y*Y-2)/4
  return ss*(p*(X-1)+q*(Y-1))/2-q*bill(ch,layers)
 vv=np.full_like(r,-1e9);layer=0.
 for l,fe in zip(layers,fee):
  vv=np.maximum(vv,offer(p/(q*fe),1/fe))
  k=2+4*layer/ss;Y=np.clip(q*np.sqrt(k/(p*p+q*q)),b,1);X=np.sqrt(k-Y*Y)
  vv=np.maximum(vv,offer(X,Y));layer+=l
 vv=np.maximum(vv,offer(a,1.))
 D=max(float(np.max(loss/vv)),2/(C)) # small-r limit 2/C
 pay=float(bill(np.array((U-W)/2+(U*U+W*W)/(8*C)),layers))
 D=max(D,(z-1)*c/(z*U-W-2*pay),c/U)
 extra=.000023770380853265174*(U+W)+(.286628372082*(U*U-1)+8.821096067153*max(0,((U+W)/1.469)**2-1))/1e6+2*(layers@clocks)
 k=1-1/z+c-D*U
 if k<0:return None
 return D*(cost+extra)+integ+k*Hc,D,layers
def obj(x):
 p=params(x);return 1 if p is None else p[0]
old=[1.0006,.2788,.00394,.00884,.013,.0196]
print('old approx',params(old),flush=True)
sol=differential_evolution(obj,[(1.,1.3),(.04,.65),(.0001,.02),(.0001,.04),(.0001,.06),(.0001,.09)],seed=4,popsize=12,maxiter=65,tol=1e-7,polish=True)
print('numeric opt',sol.x,params(sol.x),flush=True)
# Round coefficients and use verified support and boundary gap.
x=np.round(sol.x,5);p0=params(x);print('rounded',x,p0,flush=True)
def verify(x,pad):
 p0=params(x);D=math.ceil((p0[1]+pad)*1e5)/1e5
 s.D=F(str(D));s.W=F(str(x[1]));s.L=[F(str(t))for t in x[2:]]
 U=F(str(x[0]));gap,k=s.threshold(275,U)
 if not (gap>0 and k>0 and s.D*U>F('2.75')):return False
 try:cap=s.vanilla(275,U)
 except AssertionError as e:print('support fail',D,str(e)[:100],flush=True);return False
 tail=s.integral(275)+s.up(s.hi(k)*price.H(275,1))
 print('RIGOROUS A',x,'D',D,'cap',s.fmt(cap),'tail',s.fmt(tail),'TOTAL',s.fmt(cap+tail),flush=True)
 return True
for pad in (.00003,.0001,.0003,.0007,.001,.002):
 if verify(x,pad):break
