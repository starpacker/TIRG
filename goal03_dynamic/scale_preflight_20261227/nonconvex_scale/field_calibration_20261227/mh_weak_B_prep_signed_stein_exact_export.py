"""Exact rational construction then outward algebraic coefficients for fixed h,F trial."""
from mh_weak_B_prep_krylov import *
from fractions import Fraction as Fr
from mpmath import iv
from collections import defaultdict
from math import nextafter,inf
iv.dps=50;I=iv.mpf
def q(x):
 if isinstance(x,(int,np.integer)):return Fr(int(x))
 return Fr(float(x))
def ir(x):return I(x.numerator)/x.denominator
def exact_F(tr):
 poly=defaultdict(Fr)
 for l,S in enumerate(sectors):
  sc=q(cw[l])/(q(S['a_scale'])*q(S['b_scale']));A=tr[f'{l}_1_AA'][4];O=tr[f'{l}_1_OO'][4];a=tuple(S['pairs'][S['ia']]);r=S['rid'];base=defaultdict(Fr)
  for co,mp in zip(O,S['o_maps']):
   for t,z in mp.items():
    pref=sc*q(co)*q(z)
    for k,c in wickprod(neg(a),t).items():base[k]+=pref*q(c)
  for j,co in enumerate(A):
   pref=sc*q(co)
   for k,c in wickprod(neg(tuple(S['pairs'][j])),(r,)).items():base[k]-=pref*q(c)
  sym=defaultdict(Fr)
  for t,c in base.items():sym[t]+=c/2;sym[neg(t)]+=c/2
  rr=[v[1]for v in rots]
  for rid in rr:
   for t,c in sym.items():poly[key(tuple(rid[list(t)]))]+=c/len(rr)
 return {t:c for t,c in poly.items()if c}
def exact_H(tr):
 M,D,b=[tr[k]for k in ('h_M','h_D','h_b')];Kh=np.eye(len(b0))-solve(M,D,assume_a='pos');bh=solve(M,b,assume_a='pos');H=np.zeros((61,len(b0)))
 for j in range(60):H[j+1]=Kh@H[j]+bh
 co=H[[48,52,56,60]].mean(0);maps=[{(61,):Fr(1)}]+[{t:Fr(n,len(groups[ke]))for t,n in Counter(map(key,groups[ke])).items()}for ke in keys]
 ph=defaultdict(Fr)
 for c,m in zip(co,maps):
  for t,v in m.items():ph[t]+=q(c)*v
 return {t:c for t,c in ph.items()if c}
def translate(P,c):
 ratio=[(Fr(int(k))+Fr(17,10))/(Fr(int(k))+c)for k in K];out=defaultdict(Fr)
 def rec(t,left,a):
  if not t:out[key(left)]+=a;return
  p=t[0];rec(t[1:],left+(p,),a)
  for j,r in enumerate(t[1:]):
   if p+r==122:rec(t[1:j+1]+t[j+2:],left,a*(ratio[p]-1))
 for t,a in P.items():rec(t,(),a)
 return {t:ir(a)*iv.sqrt(ir(math.prod(ratio[j]for j in t))) for t,a in out.items()if a}
def write(path,P):
 maxratio=0.;n=0
 with Path(path).open('w')as f:
  print(len(P),file=f)
  for t,a in P.items():
   v=float(a.mid);mass=nextafter(float(abs(a).b),inf)
   err=max(abs(v-float(a.a)),abs(v-float(a.b)))+math.ulp(v)
   mass=max(mass,err*1e6);assert math.isfinite(v) and math.isfinite(mass)
   maxratio=max(maxratio,err/mass if mass else 0);n+=1
   print(len(t),*(list(t)+[0]*(5-len(t))),format(v,'.17g'),format(mass,'.17g'),file=f)
 return dict(count=n,max_relative_mass_error=maxratio)
def main():
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');F0=exact_F(tr);H0=exact_H(tr);print('exact source coefficient counts',len(F0),len(H0),flush=True)
 c=Fr(5,2);F=translate(F0,c);H=translate(H0,c);s=[1/(Fr(int(k))+c)for k in K];lam=1+sum(s)/2;k=H[(61,)]/(iv.sqrt(ir(s[61]))*ir(lam))
 He=defaultdict(lambda:I(0),H);del He[(61,)]
 for i,p in enumerate(W):
  for j,v in enumerate(W):
   l=ix.get(tuple(-p-v))
   if l is not None:He[key((i,j,l))]-=k*iv.sqrt(ir(s[i]*s[j]*s[l]))/6
 der=defaultdict(lambda:I(0))
 for t,a in F.items():
  m=t.count(61)
  if m:
   r=list(t);r.remove(61);der[tuple(r)]+=k*m*a/iv.sqrt(ir(s[61]))
 audit=dict(target=float(c),lambda_exact=[lam.numerator,lam.denominator],k_interval=[float(k.a),float(k.b)],F=write(HERE/'MH_PREP_SIGNED_F_EXACT.txt',F),H=write(HERE/'MH_PREP_SIGNED_H_STEIN_EXACT.txt',He),offset=write(HERE/'MH_PREP_SIGNED_F_STEIN_OFFSET_EXACT.txt',der))
 print(audit,flush=True);(HERE/'MH_WEAK_B_PREP_SIGNED_STEIN_EXACT_EXPORT.json').write_text(json.dumps(audit,indent=2)+'\n')
if __name__=='__main__':main()
