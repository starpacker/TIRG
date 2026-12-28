from fractions import Fraction as F
from itertools import product
from math import factorial,isqrt
from decimal import Decimal,localcontext,ROUND_CEILING
import json
from pathlib import Path
K={k:9*sum(x*x for x in k) for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9}
neg=lambda k:tuple(-x for x in k)
sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
bc={'b':(1,1,0),'c':(1,2,0)}
def exupper(x):
 # rational upper by positive series and geometric tail
 assert x>=0
 t=F(1);s=t
 n=0
 while n<100 or F(x,n+2)>=F(1,2):
  n+=1;t*=x/n;s+=t
 return s+t*x/(n+1)/(1-x/(n+2))
def sqrtup(x):
 N=10**18;r=F(isqrt((x*N*N).numerator//(x*N*N).denominator),N)
 return r if r*r==x else r+1/F(N)
def disp(x):
 return str(Decimal(-((-x.numerator*10**12)//x.denominator))/Decimal(10**12))
comps=[]
for m in range(1,5):
 s={k:1/F(v+m) for k,v in K.items()};Z=sum(s.values())
 logc=F(3,2)*(m-1)**2-F(m-1,2)*Z+Z**2/8
 c=exupper(logc);comps.append((c,m,s,logc))
c,m,s,logc=min(comps,key=lambda t:t[0])
out={'m':m,'density_domination_upper':disp(c),'log_upper_exact':str(logc),'cmp_all':[{'m':m0,'bound':disp(c0)} for c0,m0,_,_ in comps],'rows':{}}
# For high k and low input ±a, ∇_k U=sum_{t=±a} X_t X_{k-t}.
# Wick cross between + and − terms vanishes at k high; self expectation s[t]s[k-t] unless k-t=t (k=2t), where E|X_t|⁴=2s[t]².
# Cross possible when t=+a, other t=-a, pair X_a X_{k-a} with conjugate X_-a X_{k+a}; no pairing for k≠0,±a.
for tag,a in bc.items():
 other=bc['c' if tag=='b' else 'b'];out['rows'][tag]={}
 for th in [54,72,81]:
  G=F()
  for k in K:
   if K[k]<th:continue
   for t in [a,neg(a)]:
    c0=sub(k,t)
    if c0 in K:G+=s[t]*s[c0]*(2 if c0==t else 1)
  eta=F(th+1);h=F(1,250)
  var_upper=c*2*s[other]**2
  # e>2.718 used as rational lower
  g=F(1,50)
  endpoint=g*sqrtup(var_upper/(2*F('2.718')*eta*h))*sqrtup(c*G/eta)
  out['rows'][tag][str(th)]={'gamma_grad2':str(G),'actual_grad2_upper':disp(c*G),'var_other_upper':disp(var_upper),'coexact_endpoint_upper_including_g':disp(endpoint)}
print(out)
(Path(__file__).parent/'ENDPOINT_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
