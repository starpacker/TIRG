from pathlib import Path
import json
root=Path(__file__).resolve().parent.parent
src=root/'fn_field_R3_A_r1_peano/check.py';env={'__file__':str(src)}
exec(src.read_text().split('# Exact r1_gamma')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
Z=(0,0,0);K=lambda p:9*sum(v*v for v in p)
def rot(k,t):
 ix,sg=t;return tuple(sg[j]*k[ix[j]]for j in range(3))
P=defaultdict(lambda:defaultdict(F))
for i in set(Fa):
 j=G[0];ww=list(Fa);ww.remove(i);ww=tuple(ww)
 for t in rots:
  a1,b1=rot(i,t),rot(j,t);r1=tuple(sorted(rot(k,t)for k in ww));v=F(Fa.count(i),48)/lam(Fa+G)
  P[a1,b1][r1]+=v;P[b1,a1][r1]-=v
P={ij:{w:v for w,v in pp.items()if v} for ij,pp in P.items()if any(pp.values())}
# no internal contractions in base P (two copies of a nonzero same root, or a,-b).
assert all(len(w)==2 and w[0]!=neg(w[1]) for pp in P.values()for w in pp)
@lru_cache(None)
def p2(q):
 z=defaultdict(F)
 for k in W:
  l=sub(q,k)
  if l in WS:z[tuple(sorted((k,l)))]+=1
 return tuple(z.items())
def eps(i,j):
 z=defaultdict(F)
 for w,v in P.get((i,j),{}).items():
  z[w]+=2*d*v
  for q,u in Dword(w).items():z[q]+=v*u
 for l in W:
  for pp,q in [(P.get((l,j),{}),sub(l,i)),(P.get((i,l),{}),sub(l,j))]:
   for w,v in pp.items():
    for x,t in p2(q):
     for u,c in wigprod(w,x):z[u]+=v*t*c/2
 return {w:v for w,v in z.items()if v}
def gap_even(q):
 if q==Z:return 0
 m=max(map(abs,q))
 return 9*sum(map(abs,q))+max(2,m+m%2)
S=defaultdict(F)
for rr,vv in json.load(open(root/'tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json'))['terms']:
 w=tuple(map(tuple,rr));v=F(vv);S[w]+=v
 if len(w)==3:
  for i,j in combinations(range(3),2):
   if w[i]==neg(w[j]):S[(w[3-i-j],)]+=v*s(w[i])
cross=F(0)
pending={(i,j)for i in W for j in W if i<j};tot=F(0);nz=0;num=0
while pending:
 i,j=min(pending);o={tuple(sorted((rot(i,t),rot(j,t))))for t in rots};pending-=o;num+=1
 e=eps(i,j)
 if e:nz+=1
 q=neg(add(i,j));den=K(i)+K(j)+2+gap_even(q)
 tot+=len(o)*sum((v*v*norm(w)for w,v in e.items()),F(0))/den
 if q in WS and e:
  # minus M_phys in correction cancels pure-J to physical sign
  m=F(2*(K(j)-K(i)))/(a(i)+a(j)+a(q))
  if m:
   for w,v in S.items():
    for z,u in wigprod(w,(q,)):
     cross+=len(o)*m*v*u*e.get(z,0)*norm(z)
Dcap=F('9.665')
from math import isqrt
def sqrtup(x,D=10**14):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
err=sqrtup(Dcap*tot)
ch=((expiv(-lam(G)*h)[0]-expiv(-lam(Fa)*h)[1])/(lam(Fa)-lam(G)),(expiv(-lam(G)*h)[1]-expiv(-lam(Fa)*h)[0])/(lam(Fa)-lam(G)))
out={'gamma_signed_M_correction_unscaled':str(cross),'gamma_signed_M_correction_display':float(cross),'gamma_signed_M_correction_time_scaled':[float(z*cross)for z in ch],'scope':'actual projected two-form error from exact true operator residual and charge-aware form norm; true stationary passive density comparison only',
 'ordered_P_support':len(P),'all_pair_orbits':num,'nonzero_residual_orbits':nz,'gauss_weighted_residual_sq':str(tot),'actual_form_error_unscaled_upper':str(err),'actual_form_error_unscaled':float(err),
 'actual_form_error_time_scaled_upper':str(err*ch[1]),'actual_form_error_time_scaled':float(err*ch[1])}
print(json.dumps(out,indent=2));Path(__file__).with_name('CROSS_LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
