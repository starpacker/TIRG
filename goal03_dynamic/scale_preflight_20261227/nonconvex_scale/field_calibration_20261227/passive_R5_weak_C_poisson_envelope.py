"""Exact Gaussian Poisson control for projected C: r=0/1 unsym tensor bounds,
r>=2 exact sparse Wick contractions; actual scalar residual sign mean and
variance upper. Negative if tensor envelope too loose. No physical data.
"""
from passive_R5_weak_C_exact import *
from math import lcm
def convs(ctx):
 M,ex,K,m,s,S2,neg,*_=ctx;R=M.R;L=4*R+1;sh=2*R;W=[tuple(map(int,k))for k in M.keys]
 idx=lambda k:((k[0]+sh)*L+k[1]+sh)*L+k[2]+sh
 D=lcm(*(q.denominator for q in s));a=[int(z*D)for z in s];z=[0]*(L**3)
 for i,k in enumerate(W):
  for j,l in enumerate(W):z[idx(tuple(k[t]+l[t]for t in range(3)))]+=a[i]*a[j]
 @lru_cache(None)
 def c2(q):
  return Fr(z[idx(q)],D**2) if max(map(abs,q))<=2*R else Fr(0)
 @lru_cache(None)
 def c3(p):
  return sum(s[i]*c2(tuple(p[j]-k[j]for j in range(3)))for i,k in enumerate(W))
 return c2,c3
def evaluate(ctx,Q,degree,tables):
 M,ex,K,m,s,S2,neg,*_=ctx;u=Fr(5,3);r=Fr(str(PARAM[5][0]));S=sum(s);ell=m-r-u*S/2
 c2,c3=tables;den=prod(S2)
 Fp={t:-c/sum(Fr(K[k])+m for k in t)for t,c in Q.items()if len(t)==degree}
 R=defaultdict(Fr);r0=Fr(0);r1=defaultdict(Fr)
 def fac(t):return prod(factorial(z)for z in Counter(t).values())
 for t,c in Fp.items():
  C=Counter(t)
  for p,mul in C.items():
   T=list(t);T.remove(p);T=tuple(T);d=c*mul
   r0+=d*d*Fr(fac(T),factorial(degree-1))*prod(s[k]for k in T)*c3(tuple(map(int,M.keys[p])))
   # ell times X_p :T: exact normal order
   R[t]+=ell*d
   if neg(p) in T:
    rr=list(T);rr.remove(neg(p));R[tuple(rr)]+=ell*d*T.count(neg(p))*s[p]
   # contractions of cubic Wick displacement with 1,2,3 distinct slots
   for j,q in enumerate(T):
    TT=T[:j]+T[j+1:];r1[TT]+=-u/2*d*s[q]
   for j,k in __import__('itertools').combinations(range(len(T)),2):
    q,l=T[j],T[k];w=tuple(int(M.keys[p,i]-M.keys[neg(q),i]-M.keys[neg(l),i])for i in range(3))
    v=M.idx.get(w)
    if v is not None:
     TT=tuple(T[a]for a in range(len(T))if a not in (j,k));R[tuple(sorted(TT+(v,)))]+=-u*d*s[q]*s[l]
   for j,k,h in __import__('itertools').combinations(range(len(T)),3):
    q,l,v=T[j],T[k],T[h]
    if all(M.keys[p,i]-M.keys[neg(q),i]-M.keys[neg(l),i]-M.keys[neg(v),i]==0 for i in range(3)):
     TT=tuple(T[a]for a in range(len(T))if a not in (j,k,h));R[TT]+=-u*d*s[q]*s[l]*s[v]
 a0=iv.sqrt(ii(Fr(factorial(degree+2),1)*(u/6)**2*r0/den))
 a1=Fr(0)
 for t,z in r1.items():
  k=tuple(-sum(int(M.keys[p,i])for p in t)for i in range(3))
  a1+=z*z*Fr(fac(t),factorial(degree-2))*prod(s[p]for p in t)*c2(k)
 a1=iv.sqrt(ii(Fr(factorial(degree),1)*a1/den))
 # exactly combined r>=2 + ell before norms, retain signed scalar separately.
 R={t:z for t,z in R.items()if z}
 rhs=defaultdict(Fr)
 for t,z in R.items():
  if not t:continue
  assert R[tuple(sorted(neg(i)for i in t))]==z
  rhs[len(t)]+=z*z*fac(t)*prod(s[k]for k in t)/den
 return dict(degree=degree,r0=a0,r1=a1,parts={k:iv.sqrt(ii(z))for k,z in rhs.items()},mean=ii(R.get((),0))/iv.sqrt(ii(den)),exact_r2plus=R,phi=Fp)
def main():
 ctx=context();tables=convs(ctx);rows=[]
 for held in (0,1):
  for pair in range(3):
   P,_=build(ctx,held,pair);Q=wick(ctx,P)
   # For each n, independently price operator ΔL_G^-1 on original homogeneous C component.
   out=[];parts=defaultdict(lambda:I(0));mean=I(0);den=prod(ctx[5])
   for n in (2,4,6):
    z=evaluate(ctx,Q,n,tables);parts[n+2]+=z['r0'];parts[n]+=z['r1']
    for k,x in z['parts'].items():parts[k]+=x
    mean+=z['mean'];out.append(dict(degree=n,r0_upper=up(z['r0']),r1_upper=up(z['r1']),exact_other_parts={k:up(v)for k,v in z['parts'].items()},mean_interval=[lo(z['mean']),up(z['mean'])]))
    print(held,pair,n,out[-1],flush=True)
   sigma=iv.sqrt(sum(x*x for x in parts.values()));mu=ii(Q.get((),0))/iv.sqrt(ii(den))-mean
   row=dict(held=held,pair=[2,4,5][pair],ell_linear=float(ctx[3]-Fr(str(PARAM[5][0]))-Fr(5,6)*sum(ctx[4])),components=out,combined_sd_upper=up(sigma),actual_mean_interval=[lo(mu-I('1.428480474')*sigma),up(mu+I('1.428480474')*sigma)],reference_mean_corrected=[lo(mu),up(mu)])
   rows.append(row);print('TOTAL',row,flush=True);(HERE/'R5_PASSIVE_WEAK_C_POISSON_ENVELOPE.json').write_text(json.dumps(dict(scope='actual mean via exact Gaussian Poisson control, full orbit C, unsym tensor r0/1 bounds; negative if interval includes zero',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
