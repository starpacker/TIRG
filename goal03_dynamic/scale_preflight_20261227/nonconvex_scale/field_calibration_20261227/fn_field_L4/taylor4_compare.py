"""Exact fourth density moment with arbitrary Taylor shift and directed bounds.
Same target Gibbs and original physical kernel; Gaussian comparison only.
"""
from pathlib import Path
import sys,json,math
from fractions import Fraction as F
from mpmath import iv
sys.path.insert(0,str(Path(__file__).parent.parent))
from mh_weak_B_short_time_refine import cache_trial,wick_mom
from math import nextafter,inf
iv.dps=45
P=Path(__file__).parent
Q=json.loads((P/'WICK4_EXACT.json').read_text())['rows'];G={F(*r['c']):r['groups']for r in Q}
def I(x):return iv.mpf(x.numerator)/x.denominator
def lo(x):return nextafter(float(x.a),-inf)
def hi(x):return nextafter(float(x.b),inf)
def cumul(c,target,order,table):
 m,h2,h3,S2,S3,C0,det=table[c]
 A=(c+F(order-1)*target-order)/2;u=F(order);b=A-u*m/4;d=A*m-u*m*m/8
 v2=2*b*b*h2+u*u*S2/24
 v3=8*b**3*h3-3*b*b*u*h2*h2+b*u*u*C0-u**3*S3/8
 v4=sum((F(*v)*b**int(j)*(-u/24)**(4-int(j))for j,v in G[c].items()),F(0))
 assert v2>=0 and v4>=v2*v2
 M=6*max(F(0),A)**2/u-d
 pre=iv.sqrt(table[target][-1]/det)*iv.exp(I(d))
 return v2,v3,v4,M,pre
def evaluate(m,a,upper):
 v2,v3,v4,M,pre=m
 q=M-a
 x2=v2+a*a;x3=v3-3*a*v2-a**3;x4=v4-4*a*v3+6*a*a*v2+a**4
 low=I(1-a+x2/2+x3/6)
 if not upper:return pre*iv.exp(I(a))*low
 # Fourth-order Taylor remainder coefficient monotonic in argument; exact
 # integral representation gives limit1/24 at q=0 and positivity.
 z=I(q)
 kap=iv.mpf(1)/24 if q==0 else (iv.exp(z)-1-z-z*z/2-z*z*z/6)/(z**4)
 return pre*iv.exp(I(a))*(low+kap*I(x4))
def old_upper(m):
 v2,v3,v4,M,pre=m;z=I(M)
 kap=(iv.exp(z)-1-z)/(z*z)if M else iv.mpf(1)/2
 return pre*(1+kap*I(v2))
def run():
 targets=[F(i,10)for i in range(13,36)];refs=sorted(G);table={c:cache_trial(c) for c in set(refs+targets)}
 rows=[]
 for target in targets:
  # Exact objective bounds for common root precision grid; Taylor center
  # proposal on fixed rational grid (not sampling or use of held values).
  L=[];U=[];oldL=[];oldU=[]
  for c in refs:
   m1=cumul(c,target,1,table);m2=cumul(c,target,2,table)
   # derivative criterion m3-3 a m2-a^3 =0 guides lower proposal;
   # easy fixed rational shifts spanning typical centered moments.
   sl=[F(j,10)for j in range(-20,21)]
   l,a=max(((evaluate(m1,z,False),z)for z in sl),key=lambda x:lo(x[0]))
   u,z=min(((evaluate(m2,t,True),t)for t in sl),key=lambda x:hi(x[0]))
   ou=old_upper(m2)
   L.append((l,c,a));U.append((u,c,z,'Taylor4'));U.append((ou,c,F(0),'old2'))
   oldL.append((evaluate(m1,F(0),False),c));oldU.append((ou,c))
  zl,c1,a1=max(L,key=lambda z:lo(z[0]));up,c2,a2,method=min(U,key=lambda z:hi(z[0]))
  ol,oc1=max(oldL,key=lambda z:lo(z[0]));ou,oc2=min(oldU,key=lambda z:hi(z[0]))
  cv=iv.sqrt(up/zl**2-1);ocv=iv.sqrt(ou/ol**2-1)
  mean,var=wick_mom(target,finite_damping=True);err=iv.sqrt(I(var))*cv
  m1=cumul(c1,target,1,table);m2=cumul(c2,target,2,table)
  row=dict(target=float(target),normalizer_lower=lo(zl),second_upper=hi(up),CV_upper=hi(cv),old_CV_upper=hi(ocv),ref1=float(c1),ref2=float(c2),shift1=float(a1),shift2=float(a2),upper_method=method,
      moment4_at_ref1=float(m1[2]),moment4_at_ref2=float(m2[2]),static_lower=lo(I(mean)-err),static_mean=float(mean),static_sd=math.sqrt(float(var)))
  rows.append(row);print(row,flush=True)
 out=dict(scope='rigorous exact L4 and shifted Taylor Gaussian density comparison only; original MH finite-step Gate D not decided',refs=len(refs),rows=rows,best_static=max(rows,key=lambda z:z['static_lower']),best_CV=min(rows,key=lambda z:z['CV_upper']))
 (P/'TAYLOR4_COMPARISON.json').write_text(json.dumps(out,indent=2)+'\n')
 print('BEST STATIC',out['best_static'],flush=True);print('BEST CV',out['best_CV'],flush=True)
if __name__=='__main__':run()
