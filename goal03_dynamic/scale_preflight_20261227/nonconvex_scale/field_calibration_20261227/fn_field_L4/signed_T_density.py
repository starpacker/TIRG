"""Signed density linear proxy for frozen static T; exact TL correlation.
No physical data. Acceptance penalty uses existing rejection-mean bound.
"""
from pathlib import Path
import sys,math,json
sys.path.insert(0,str(Path(__file__).parent.parent))
from mh_weak_B_short_time_selection import *
from taylor4_compare import cumul,evaluate,cache_trial,I,lo,hi
from mpmath import iv
iv.dps=50
P=Path(__file__).parent
def Tpoly(c):
 s=[1/(F(int(k))+c)for k in K];raw=defaultdict(F)
 dr=[1-F(1,1000)*(F(k)+F(17,10))for k in (9,18,45)]
 wc=[C[l]*sum((dr[(l+1)%3]*dr[(l+2)%3])**j*dr[l]**(3-j)for j in range(4))/4 for l in range(3)]
 wgt=[2*x-sum(wc)for x in wc]
 for t in tri:
  for l,r in enumerate(t):
   p,q=t[(l+1)%3],t[(l+2)%3]
   for i,j,val in fcoef[r]:raw[tuple(sorted((p,q,i,j)))]+=wgt[l]*val/len(tri)
 pol=defaultdict(F)
 for t,v in raw.items():
  for u,k in wickify(t,s).items():pol[u]+=v*k
 m=pol.pop((),F(0));var=F(0);corr2=corr4=F(0);b=(c-1)/2-sum(s)/4
 for t,v in pol.items():
  assert all(sum(int(W[i,j])for i in t)==0 for j in range(3))
  n=math.prod(s[i]for i in t)*math.prod(math.factorial(k)for k in Counter(t).values())
  var+=v*v*n
  mult=math.factorial(len(t))//math.prod(math.factorial(k)for k in Counter(t).values())
  if len(t)==2:corr2+=v*b*mult*n
  elif len(t)==4:corr4+=v*(-F(1,24))*mult*n
  else:raise ValueError('unexpected chaos')
 return m,var,corr2,corr4
def run():
 rows=json.loads((P/'TAYLOR4_COMPARISON.json').read_text())['rows'];C0=[F(str(r['target']))for r in rows];table={c:cache_trial(c)for c in C0}
 R=I(F('0.0664526566644'));out=[]
 for r,c in zip(rows,C0):
  m,var,c2,c4=Tpoly(c);v2,v3,v4,M,pre=cumul(c,c,1,table)
  zuraw=iv.mpf(str(math.nextafter(r['normalizer_lower'],-math.inf))) # exact lower for raw normalization
  Zlo=zuraw/pre # ratio interval; take lower
  zbound=min((evaluate((v2,v3,v4,M,pre),F(j,10),True)for j in range(-20,21)),key=lambda z:hi(z))
  Zhi=zbound/pre
  # R=e^L-1-L nonnegative. Centered norm using exact L4 and mean lower.
  kap=(iv.exp(I(M))-1-I(M))/I(M)**2
  Erlo=max(F(0),v2/2+v3/6)
  sdR=iv.sqrt(kap*kap*I(v4)-I(Erlo)**2)
  corr=I(c2+c4);covnum=corr-iv.sqrt(I(var))*sdR
  covlo=covnum.a/(Zhi.b if covnum.a>=0 else Zlo.a)
  true_mean_lower=I(m)+covlo
  Dmax=iv.exp(I(M))/Zlo.a
  # EβD=r; 0<=β<=1 and D<=Dmax imply variance bound.
  sdrej=iv.sqrt(Dmax*R-R*R)
  accepted=(1-R)*I(m)+covlo-iv.sqrt(I(var))*sdrej
  # Alternative centered density-proxy bound for rejection D²:
  cv=iv.mpf(str(math.nextafter(r['CV_upper'],math.inf)))
  # Eν βD² <= r + CV sqrt(Eν β²D²) -> solve quadratic.
  Y=(cv+iv.sqrt(cv*cv+4*R))/2
  alt=(1-R)*I(m)+covlo-iv.sqrt(I(var))*iv.sqrt(Y*Y-R*R)
  ans=dict(c=float(c),Tmean=float(m),Tsd=math.sqrt(float(var)),TL2=float(c2),TL4=float(c4),Lvar=float(v2),L4=float(v4),density_residual_sd_upper=hi(sdR),normalized_Tcov_lower=lo(covlo),mu_T_lower=lo(true_mean_lower),relative_density_cap_upper=hi(Dmax),rejection_sd_upper=hi(sdrej),accepted_cap_lower=lo(accepted),accepted_CV_lower=lo(alt))
  print(ans,flush=True);out.append(ans)
 ans=dict(scope='directed signed static T Gaussian density proxy and rejection-cap comparator, unchanged rejection mean bound; one-edge only',rows=out,best=max(out,key=lambda z:max(z['accepted_cap_lower'],z['accepted_CV_lower'])))
 (P/'SIGNED_T_DENSITY.json').write_text(json.dumps(ans,indent=2)+'\n')
 print('BEST',ans['best'],flush=True)
if __name__=='__main__':run()
