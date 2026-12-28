"""Small actual original R3 current-score trace price, exact Wick and recovered density intervals.
No physical paths, no large graph. Uses already certified T residual per shell.
"""
from fractions import Fraction as F
from itertools import product,permutations
from collections import defaultdict,Counter
from functools import lru_cache
from math import factorial,prod,isqrt
from pathlib import Path
from decimal import Decimal
import json,hashlib
ROOT=Path(__file__).resolve().parents[1]
CO=ROOT/'recovery_archives/collab/TIRG_Phase03_mixing';PH=ROOT/'recovery_archives/phase_shared'
M=CO/'base/density_history_filter/moments.json';CE=CO/'base/density_odd_center/center.json';PP=CO/'main/price.json';GP=PH/'fn_history_original_typical/TIRG_Phase03_typical/upper/raw/g.json'
mom=json.load(open(M));cen=json.load(open(CE));pr=json.load(open(PP))
sigma=F('.4251917227372341');eps=F('.345526233362120686')
m=F('.824');g=F('.02');O=(0,0,0)
K={a:9*sum(i*i for i in a)for a in product(range(-3,4),repeat=3)if sum(i*i for i in a)<=9}
modes=list(K);q={a:F(k)+F('2.974')for a,k in K.items()};s={a:1/v for a,v in q.items()}
trace=sum(s.values());e1=F('2.974')-1-(m*m+trace)/2
neg=lambda a:tuple(-x for x in a)
sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
wr=lambda z:tuple(sorted(z))
N=10**15
def rt(x,up=True):
 assert x>=0
 a=F(isqrt((x*N*N).numerator//(x*N*N).denominator),N)
 return a if not up or a*a==x else a+F(1,N)
def fl(x,up=True,p=12):
 n=10**p;a=-((-x.numerator*n)//x.denominator)if up else (x.numerator*n)//x.denominator
 return str(Decimal(a)/Decimal(n))
def comb(*terms):
 out=defaultdict(F)
 for a,P in terms:
  for z,v in P.items():out[z]+=a*v
 return {z:v for z,v in out.items()if v}
def conj(P):return {wr(neg(x)for x in z):v for z,v in P.items()}
@lru_cache(None)
def wp(A,B):
 if not A:return ((B,F(1)),)
 p=A[0];out=defaultdict(F)
 for z,v in wp(A[1:],B):out[wr((p,)+z)]+=v
 for i,k in enumerate(B):
  if k==neg(p):
   for z,v in wp(A[1:],B[:i]+B[i+1:]):out[z]+=s[p]*v
 return tuple((z,v)for z,v in out.items()if v)
def mul(P,Q):
 out=defaultdict(F)
 for a,v in P.items():
  for b,w in Q.items():
   # cache short first; exact contraction symmetry
   if len(a)>len(b):a1,b1=b,a
   else:a1,b1=a,b
   for z,c in wp(a1,b1):out[z]+=v*w*c
 return {z:v for z,v in out.items()if v}
@lru_cache(None)
def sym(ks):
 qs=[F(x)+F('2.974')for x in ks]
 return sum(q*(F(sum(ks)-2*k,100)-m/2)for q,k in zip(qs,ks))/sum(qs)
def quad_and_D(k):
 U=defaultdict(F);D=defaultdict(F);D[(k,)]+=e1
 for p in K:
  a=sub(k,p)
  if a in K:
   y=F(K[p]+K[a]-K[k],100)-m/2
   U[wr((p,a))]+=y-sym(tuple(sorted((K[k],K[p],K[a]))))
   D[wr((p,a))]+=y
  for a in K:
   b=sub(sub(k,p),a)
   if b in K:D[wr((p,a,b))]-=F(1,6)
 return {z:v for z,v in U.items()if v},{z:v for z,v in D.items()if v}
@lru_cache(None)
def weight(z):return prod(s[k]for k in z)*prod(factorial(n)for n in Counter(z).values())
def norm2(P,center=False):return sum(v*v*weight(z)for z,v in P.items()if z or not center)
def meanvar(P):return P.get((),F()),norm2(P,True)
def real(P):return comb((F(1,2),P),(F(1,2),conj(P)))
# exact recovered g4 center for actual EZ and optional static weighted moments
maps=[{k:tuple(k[p[i]]*sg[i]for i in range(3))for k in modes}for p in permutations(range(3))for sg in product((-1,1),repeat=3)]
@lru_cache(None)
def canon(z):return min(wr(m[k]for k in z)for m in maps)
@lru_cache(None)
def orbit(z):return len({wr(m[k]for k in z)for m in maps})
def proj(P):
 out={};seen=set()
 for z,v in P.items():
  if not v or z in seen:continue
  zs={wr(m[k]for k in z)for m in maps}
  seen.update(zs);out[min(zs)]=sum(P.get(h,F())for h in zs)
 return out
G={}
for h,gn,v in json.load(open(GP),parse_float=Decimal):
 z=canon(wr(modes[i]for i in bytes.fromhex(h)));assert z not in G
 G[z]=F(round(F(v)*10**12),10**12)if h else F(1)
gnorm=sum(v*v*orbit(z)*prod(s[k]for k in z)/prod(factorial(n)for n in Counter(z).values())for z,v in G.items()if z)
assert gnorm<=F('.189791559169243914')**2
def g4price(P):
 P=proj(P);a=sum(v*G.get(z,F())*prod(s[k]for k in z)for z,v in P.items())
 v=sum(c*c*weight(z)/orbit(z)for z,c in P.items()if z)
 fee=eps*rt(v);return a-fee,a+fee,a
Z={():m*m+trace,(O,):2*m}
for k in K:Z[wr((k,neg(k)))]=Z.get(wr((k,neg(k))),F())+1
Zlo,Zhi,Zcenter=g4price(Z)
# retain tighter certified old upper if relevant
Zhi=min(Zhi,F('4.37358222603'))
out={'scope':'Original actual R3 nonzero drive H=0,r=u=1,g=.02; signed current trace δscore from recovered actual T bounds and exact small Gaussian comparison; no new trajectories',
     'Z_interval':[fl(Zlo,False),fl(Zhi)],'Z_g4_center':fl(Zcenter),
     'r_eff_interval':[fl(1+Zlo/2,False),fl(1+Zhi/2)],'rows':[],
     'input_shas':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()for p in [M,CE,PP,GP]}}
for name,key,k,n in [('b','d',(1,1,0),12),('c','c',(1,2,0),24)]:
 U,D=quad_and_D(k);R=comb((F(1),D),(F(-1),U));Dminus=comb((F(1),D),(F(-2),U))
 # Q=|U|²-Re Ubar D = -Re Ubar(D-U), exact signed Gaussian Wick.
 Q=real(comb((F(-1),mul(conj(U),R))))
 mu,var=meanvar(Q);fee=sigma*rt(var)
 qlo,qhi,qcenter=g4price(Q);qlo=max(qlo,mu-fee);qhi=min(qhi,mu+fee)
 # actual certified Dminus L2 upper via exact gamma m2 + archived gamma v4 upper and original density radius
 dm2=norm2(Dminus);v4=F(mom['-1'][key]['v4']);assert v4>=dm2*dm2
 dm2actual=dm2+sigma*rt(v4-dm2*dm2);dmnorm=rt(dm2actual)
 # center.json mu2 plus shared nonlinear current correction
 tbound=rt(F(cen[str(K[k])]['mu2']))+F('.015918660718898639245')/rt(F(n),False)
 linear=tbound*dmnorm
 halflo=qlo-linear;halfhi=qhi+linear+tbound*tbound
 plo,phi=map(F,(pr['P'+name]['lo'],pr['P'+name]['hi']))
 blo=K[k]+1+Zlo/2-1/plo;bhi=K[k]+1+Zhi/2-1/phi
 dlo=max(F(0),blo+halflo);dhi=bhi+halfhi
 # separate actual static W terms, no weighted T² price
 Spoly={():s[k],wr((k,neg(k))):F(1)}
 Smul=mul(Spoly,Spoly);Slo,Shi,_=g4price(Smul)
 zs=mul(Z,Spoly);ZSlo,ZShi,_=g4price(zs)
 covlo=ZSlo-Zhi*phi;covhi=ZShi-Zlo*plo
 M2lo=Slo/(phi*phi);M2hi=Shi/(plo*plo)
 # Wbare = M2-3+P(K+r_eff)+.5Cov(Z,S)
 Wbarelo=M2lo-3+plo*(K[k]+1+Zlo/2)+covlo/2
 Wbarehi=M2hi-3+phi*(K[k]+1+Zhi/2)+covhi/2
 result={'mode':name,'Q_words':len(Q),'Q_gamma_mean':fl(mu),'Q_gamma_norm_centered':fl(rt(var)),
         'Q_unaveraged_sigma_interval':[fl(mu-fee,False),fl(mu+fee)],'Q_g4_center':fl(qcenter),'Q_actual_interval':[fl(qlo,False),fl(qhi)],'Dminus_actual_L2_upper':fl(dmnorm),'T_actual_L2_upper':fl(tbound),
         'cross_T_remainder_upper':fl(linear),'T2_upper':fl(tbound*tbound),
         'half_div_v_interval':[fl(halflo,False),fl(halfhi)],
         'P_interval':[str(plo),str(phi)],'delta_bare_interval':[fl(blo,False),fl(bhi)],
         'delta_score_interval':[fl(dlo,False),fl(dhi)],
         'M2_interval':[fl(M2lo,False),fl(M2hi)],'Cov_ZS_interval':[fl(covlo,False),fl(covhi)],
         'W_static_only_interval':[fl(Wbarelo,False),fl(Wbarehi)],'W_actual_weighted_current_unpaid':True,
         'exact':{'Q_mean':str(mu),'Q_var':str(var),'T_bound':str(tbound),'Dminus2_upper':str(dm2actual),'half_div_lower':str(halflo),'half_div_upper':str(halfhi),'delta_score_lower':str(dlo),'delta_score_upper':str(dhi),'Q_actual_lower':str(qlo),'Q_actual_upper':str(qhi)}}
 out['rows'].append(result)
 print(name,{k:v for k,v in result.items()if k!='exact'},flush=True)
(Path(__file__).parent/'ACTIVE_BC_SCORE_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
print('Z',out['Z_interval'],flush=True)
