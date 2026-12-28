"""Cheap exact first-order OU-reference static signed source and rigorous coarse true second residual upper."""
from fractions import Fraction as F
from pathlib import Path
import json
from decimal import Decimal
C=Path('recovery_archives/collab/TIRG_Phase03_mixing')
exec((C/'partner/pentad_controls12.py').read_text().split('# W_A* Q')[0])
b=(1,1,0);c=(1,2,0);h=F('.004')
rho2=rt(1+sig*sig)
def addp(dst,p,c=F(1)):
 for w,v in p.items():
  if v:dst[w]+=c*v
def mulp(A,B):
 out=defaultdict(F)
 for w,v in A.items():
  for l,u in B.items():
   for z,x in wickmul(w,l).items():out[z]+=v*u*x
 return out
def R(k):
 p=defaultdict(F)
 for w,v in D(k).items():
  for t,c0 in wickmul(w,(neg(k),)).items():
   p[t]+=v*c0;p[word(tuple(neg(i)for i in t))]+=v*c0
 return p
fb={word((b,neg(b))):F(1)};fc={word((c,neg(c))):F(1)}
Rb,Rc=R(b),R(c)
def norms(P):
 N=defaultdict(F)
 for w,v in P.items():
  if v:N[len(w)]+=v*v*prod(factorial(j)for j in Counter(w).values())*prod(s[k]for k in w)
 return N
def gradnorm(P):
 N=defaultdict(F)
 for w,v in P.items():
  for k,n in Counter(w).items():
   rem=list(w);rem.remove(k)
   N[len(w)-1]+=v*v*n*n*prod(factorial(i)for i in Counter(rem).values())*prod(s[k]for k in rem)
 return N
def pbound(N,p):
 fac=rho2
 n=p
 while n>1:fac=rt(fac);n//=2
 return fac*rt(sum((2*p-1)**d*v for d,v in N.items()))
T=10**15
def appr(x):return F(round(x*T),T)
def exp_appr(v):
 x=v*h;assert 0<=x<=F('1.4')
 # error < 10^-15 including rounding
 assert x**31/factorial(31)<F(1,10**17)
 return appr(sum((-x)**n/factorial(n)for n in range(31)))
@lru_cache(None)
def kern_appr(a,b):
 x=h*max(a,b);assert 0<=x<=F('1.4')
 assert h*x**31/factorial(31)<F(1,10**17)
 z=h*sum(F((-1)**n)*h**n*sum(a**j*b**(n-j)for j in range(n+1))/factorial(n+1)for n in range(31))
 return appr(z)
rbeta,ralpha=2*q[c],2*q[b]
P=defaultdict(F)
addp(P,mulp(fb,fc),exp_appr(rbeta)-exp_appr(ralpha))
Qb={w:v*kern_appr(ralpha,sum(q[k]for k in w))for w,v in Rb.items()}
Qc={w:v*kern_appr(rbeta,sum(q[k]for k in w))for w,v in Rc.items()}
addp(P,mulp(fb,Qc));addp(P,mulp(fc,Qb),F(-1))
# full cubic symmetry and exact inherited g4
Po=defaultdict(F)
for w,v in P.items():
 if v:Po[orbitkey(w)]+=v
variance=sum(v*v*prod(factorial(i)for i in Counter(w).values())*prod(s[k]for k in w)/norbit(w)for w,v in Po.items()if w and v)
gg=json.load(open('recovery_archives/phase_shared/fn_history_original_typical/TIRG_Phase03_typical/upper/raw/g.json'),parse_float=Decimal)
G={}
for hx,gn,gv in gg:
 w=word(tuple(modes[i]for i in bytes.fromhex(hx)))
 G[orbitkey(w)]=F(round(F(gv)*10**12),10**12)if hx else F(1)
assert len(G)==848
gnorm=sum(v*v*norbit(w)*prod(s[k]for k in w)/prod(factorial(i)for i in Counter(w).values())for w,v in G.items()if w)
assert gnorm<=F('.189791559169243914')**2
mean=sum(v*G.get(w,F())*prod(s[k]for k in w)for w,v in Po.items())
rad=F('.345526233362120686')*rt(variance)
fb2=pbound(norms(fb),2);fc2=pbound(norms(fc),2)
Rb2=pbound(norms(Rb),2);Rc2=pbound(norms(Rc),2)
roundfee=F(1,T)*(2*fb2*fc2+fb2*Rc2+fc2*Rb2)
# Actual P_t L² contraction, previous original full D L4 upper; OU diagonal factors do not enlarge any derivative rank.
gb=pbound(gradnorm(Rb),4);gc=pbound(gradnorm(Rc),4)
err=h*h/2*F('34.458')*(fb2*gc+fc2*gb)
out={'scope':'actual original signed leading static polynomial interval + coarse second Duhamel residual. Gaussian is reference only, every coefficient rounded with paid fee. No simulation or graph.','orbit_count':len(Po),'leading_g4_mean':float(mean),'leading_radius':float(rad),'round_fee':float(roundfee),'leading_interval':[float(mean-rad-roundfee),float(mean+rad+roundfee)],'fb2':float(fb2),'fc2':float(fc2),'gradRb4':float(gb),'gradRc4':float(gc),'second_residual_fee':float(err),'full_abs_upper':float(abs(mean)+rad+roundfee+err),'exact_mean':str(mean),'exact_variance':str(variance),'exact_remainder':str(err),'exact_round_fee':str(roundfee)}
Path(__file__).with_name('BC_OU_FIRST_SIGNED_PREFLIGHT.json').write_text(json.dumps(out,indent=2)+'\n')
print({k:v for k,v in out.items()if not k.startswith('exact')})
# Use already paid true static derivative F'=2M, subtract same K(h)F' from signed leading polynomial.
K= kern_appr(ralpha,rbeta)
Pd=defaultdict(F,P)
addp(Pd,mulp(fb,fc),-K*(ralpha-rbeta))
addp(Pd,mulp(fb,Rc),-K)
addp(Pd,mulp(fc,Rb),K)
Pod=defaultdict(F)
for w,v in Pd.items():
 if v:Pod[orbitkey(w)]+=v
vard=sum(v*v*prod(factorial(i)for i in Counter(w).values())*prod(s[k]for k in w)/norbit(w)for w,v in Pod.items()if w and v)
med=sum(v*G.get(w,F())*prod(s[k]for k in w)for w,v in Pod.items());radd=F('.345526233362120686')*rt(vard)
M=F('.000137808908');kround=F(1,T)
corrected={'leading_minus_KFprime_mean':float(med),'leading_minus_KFprime_radius':float(radd),'known_KFprime_abs':float(2*M*(K+kround)),'corrected_static_abs_upper':float(abs(med)+radd+roundfee+2*M*(K+kround)),'second_residual_fee_unchanged':float(err),'exact_mean':str(med),'exact_variance':str(vard)}
Path(__file__).with_name('BC_OU_FIRST_SIGNED_CORRECTED.json').write_text(json.dumps(corrected,indent=2)+'\n')
print({k:v for k,v in corrected.items()if not k.startswith('exact')})
