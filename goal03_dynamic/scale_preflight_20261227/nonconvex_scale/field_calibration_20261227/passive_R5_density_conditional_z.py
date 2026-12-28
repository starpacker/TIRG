"""Strict binary R5 normalizer lower via exact conditional high Gaussian Wick
moments and directed zero-mode integral. Independent mathematical integration,
not new physical data. High Gaussian comparison mass may vary with x using
pointwise max of valid lower integrands; all candidate masses fixed."""
from fractions import Fraction as F
from math import factorial,lcm,nextafter,inf
from itertools import product
from collections import defaultdict
from mpmath import iv
import json
from pathlib import Path
iv.dps=45;I=iv.mpf
def q(x):return I(x.numerator)/x.denominator
def up(x):return nextafter(float(x.b),inf)
def lo(x):return nextafter(float(x.a),-inf)
W=[p for p in product(range(-5,6),repeat=3)if 0<sum(i*i for i in p)<=25];K=[9*sum(i*i for i in p)for p in W];N=len(K);assert N==514
a=F(6547816333015511,2251799813685248);r=F(-4462154872427011,2251799813685248);u=F(7505999378950827,4503599627370496)
def setup(c):
 s=[1/(F(k)+c)for k in K];S=sum(s);d=lcm(*(x.denominator for x in s));f={w:int(x*d)for w,x in zip(W,s)};f2=defaultdict(int)
 for p,v in f.items():
  for z,b in f.items():f2[(p[0]+z[0],p[1]+z[1],p[2]+z[2])]+=v*b
 # Degree triangle 2,3,4 needs conv3 only where other two legs supported (<=2R).
 need=set(f2);f3=defaultdict(int)
 for p in need:
  f3[p]=sum(v*f2.get((p[0]-z[0],p[1]-z[1],p[2]-z[2]),0)for z,v in f.items())
 f0={(0,0,0):1};cv=[f0,f,f2,f3]
 m2={2:F(2*sum(v*v for v in f.values()),d**2),3:F(6*sum(v*f2[w]for w,v in f.items()),d**3),4:F(24*sum(v*v for v in f2.values()),d**4)}
 m3={}
 for i,j,k in product((2,3,4),repeat=3):
  e=(i+j-k)//2;h=(i+k-j)//2;t=(j+k-i)//2
  if min(e,h,t)<0 or 2*e!=i+j-k:continue
  assert max(e,h,t)<=3
  D=[cv[n]for n in (e,h,t)];p0=min(D,key=len);m=sum(D[0].get(w,0)*D[1].get(w,0)*D[2].get(w,0)for w in p0)
  mult=F(factorial(i)*factorial(j)*factorial(k),factorial(e)*factorial(h)*factorial(t));m3[(i,j,k)]=mult*F(m,d**(e+h+t))
 # check Gaussian 2,2,2
 assert m3[2,2,2]==8*sum(x**3 for x in s)
 det=iv.sqrt(prod(q((F(k)+a)/(F(k)+c))for k in K));m2={i:q(v)for i,v in m2.items()};m3={ijk:q(v)for ijk,v in m3.items()}
 print('prepared',c,'S',float(S),flush=True)
 return q(c),q(S),det,m2,m3
from math import prod
def integrand(x,params,shift=F(0)):
 c,S,det,m2,m3=params;rr=q(r);uu=q(u);aa=q(a)
 # Includes zero Gaussian density. x^2 range directed.
 x2=x*x;b={2:(c-rr)/2-uu*(x2+S)/4,3:-uu*x/6,4:-uu/24}
 base=-rr*x2/2-uu*x2*x2/24+(c-rr)*S/2-uu*x2*S/4-uu*S*S/8
 pref=iv.sqrt(aa/(2*iv.pi))*det*iv.exp(base)
 m2v=sum(b[k]**2*m2[k]for k in m2);m3v=sum(b[i]*b[j]*b[k]*z for (i,j,k),z in m3.items());t=q(shift)
 cf=iv.exp(t)*(1-t+(m2v+t*t)/2+(m3v-3*t*m2v-t*t*t)/6)
 return pref*max(I(1).a,cf.a)
def run():
 masses=[F(2),F(3),F(4),F(5),F(6)];p=[setup(c)for c in masses];step=F(1,500);n=int(F(6)/step);acc=I(0)
 for j in range(n):
  x=I([q(j*step).a,q((j+1)*step).b]);vals=[integrand(x,z,t)for z in p for t in (F(0),F(-1,2),F(-1))]
  acc+=2*q(step)*max(v.a for v in vals)
  if j%500==499:print(j,lo(acc),flush=True)
 raw=I('2909724.0539085856');res=dict(scope='directed binary active-calibrated even passive R5 conditional Gaussian exact Wick normalizer lower, no new physical information',mass_choices=list(map(str,masses)),step=str(step),L=6,Z_lower=lo(acc),combined_old_second_upper=up(raw),CV_upper=up(iv.sqrt(raw/(acc*acc)-1)),D2_upper=up(iv.sqrt(raw)/acc))
 Path('R5_DENSITY_CONDITIONAL_Z_LOWER.json').write_text(json.dumps(res,indent=2)+'\n');print(res,flush=True)
if __name__=='__main__':run()
