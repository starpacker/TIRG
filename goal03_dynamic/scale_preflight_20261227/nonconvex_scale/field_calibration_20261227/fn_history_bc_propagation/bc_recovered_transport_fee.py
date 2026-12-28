"""Use inherited exact original source formula and existing actual moment certs; single power residual polynomial only."""
from fractions import Fraction as F
from pathlib import Path
import json
C=Path('recovery_archives/collab/TIRG_Phase03_mixing')
source=C/'partner/pentad_controls12.py'
# Load ONLY existing verified definitions (no graph, fit, source sweep)
exec(source.read_text().split('# W_A* Q')[0])
from math import factorial,prod
base=C/'base'
def load(path):return json.load(open(base/path))
mom=load('density_history_filter/moments.json'); cen=load('density_odd_center/center.json')
rho2=rt(1+sig*sig)
rs=F('.015918660718898639245')
rows=[]
for key,k,N,lo,hi in [('d',(1,1,0),6,F('.047734'),F('.047763')),('c',(1,2,0),12,F('.020851'),F('.020855'))]:
 p=defaultdict(F)
 for w,v in D(k).items():
  for t,c0 in wickmul(w,(neg(k),)).items():
   p[t]+=v*c0; p[word(tuple(neg(i) for i in t))]+=v*c0
 p[()]+=2
 # R_i=(L+2q)(S_i-P_i); constant interval from true P bound
 C0=max(abs(p[()]-2*q[k]*lo),abs(p[()]-2*q[k]*hi))
 rank=defaultdict(F)
 rank[0]=C0*C0
 for w,v in p.items():
  if w:rank[len(w)]+=v*v*prod(factorial(n)for n in Counter(w).values())*prod(s[i]for i in w)
 def hbound(p):
  # μ Lp <= ||rho||2^(1/p) γ L2p ; exact power root for p=2,4
  fac=rho2
  n=p
  while n>1:fac=rt(fac);n//=2
  return fac*rt(sum((2*p-1)**d*v for d,v in rank.items()))
 X4=rt(rt(2+sig*rt(F(20,N))))/rt(q[k]) # rounding denominator lower handled below
 # directed lower for sqrt(q)
 def rlo(v):return F(isqrt(int(v*10**100)),10**50)
 X4=rt(rt(2+sig*rt(F(20,N))))/rlo(q[k])
 D4=rt(F(mom['1'][key]['norm4_squared']));D04=rt(F(mom['-1'][key]['norm4_squared']))
 T2=rt(F(cen[str(K(k))]['mu2']))+rs/rlo(F(2*N))
 R2=min(hbound(2),2*D4*X4)
 R02=2*D04*X4
 R4=hbound(4)
 # old moment-only fallback, exact valid Gaussian L16 norm from gamma D L2≤v4^1/4
 X8=rt(rt(rt(F(24)+sig*rt(F(factorial(8)-24**2,N)))))/rlo(q[k])
 D8=rt(rt(rt(rho2)))*rt(F(15**3))*rt(rt(F(mom['1'][key]['v4'])))
 fallback=2*X8*D8+max(abs(2-2*q[k]*lo),abs(2-2*q[k]*hi))
 R4=min(R4,fallback)
 rows.append(dict(mode=k,R2=R2,R02=R02,R4=R4,X4=X4,T2=T2,rank_sq={str(d):str(v)for d,v in sorted(rank.items())},R4_via_rank=hbound(4),R4_fallback=fallback))
r,t=rows
fee=r['R02']*t['R2']+t['R02']*r['R2']+4*r['T2']*r['X4']*t['R4']+4*t['T2']*t['X4']*r['R4']
a,b,h=F('41.948'),F('95.948'),F('.004')
def expbox(x):
 assert 0<=x<1
 z=sum((-x)**i/factorial(i)for i in range(32));return z,z+x**32/factorial(32)
al,au=expbox(a*h);bl,bu=expbox(b*h)
Khi=(au-bl)/(b-a);Hhi=((1-al)/a-(1-bu)/b)/(b-a)
M=F('.0001680971')
Fhi=2*M*Khi+Hhi*fee
out={'scope':'actual original bc finite gap absolute upper from recovered conditional original moment certificate, old static M endpoint, no true time data. R4 hypercontractivity of exact single-mode power residual, not high graph. No fixed gap sign.','rows':rows,'S_fee':fee,'K_upper':Khi,'H_upper':Hhi,'M_static_abs':M,'F_abs_upper':Fhi,'F_over_h_upper':Fhi/h,'S_needed_for_curvature_abs_seed':F('.0002227004111624599296')}
def conv(x):
 if isinstance(x,F):return {'exact':str(x),'display':float(x)}
 if isinstance(x,list):return [conv(v)for v in x]
 if isinstance(x,dict):return {k:conv(v)for k,v in x.items()}
 return x
Path(__file__).with_name('BC_RECOVERED_TRANSPORT_FEE.json').write_text(json.dumps(conv(out),indent=2)+'\n')
for row in rows:print({k:float(v)for k,v in row.items()if isinstance(v,F)})
print('Sfee,Fabs,F/h',float(fee),float(Fhi),float(Fhi/h))
