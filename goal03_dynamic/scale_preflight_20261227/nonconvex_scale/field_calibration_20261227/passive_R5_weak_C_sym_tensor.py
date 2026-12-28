"""Exact integer overlap-class norm of a symmetric neutral tensor:
F on ordered residual tuple T, append G=2 or3 unconstrained charge-completing
legs. No huge output expansion. Gaussian physical covariance exact rational.
"""
from passive_R5_weak_C_poisson_envelope import *
from math import comb
def integer_cov(ctx):
 M,ex,K,m,s,S2,neg,*_=ctx;R=M.R;L=4*R+1;sh=2*R;W=[tuple(map(int,k))for k in M.keys];mode={q:i for i,q in enumerate(W)}
 idx=lambda k:((k[0]+sh)*L+k[1]+sh)*L+k[2]+sh
 D=lcm(*(q.denominator for q in s));a=[int(z*D)for z in s];z=[0]*(L**3)
 for i,k in enumerate(W):
  for j,l in enumerate(W):z[idx(tuple(k[t]+l[t]for t in range(3)))]+=a[i]*a[j]
 @lru_cache(None)
 def conv(n,q):
  if n==0:return int(q==(0,0,0))
  if n==1:return a[mode[q]] if q in mode else 0
  if n==2:return z[idx(q)] if max(map(abs,q))<=2*R else 0
  if n==3:
   return sum(a[i]*conv(2,tuple(q[j]-k[j]for j in range(3)))for i,k in enumerate(W))
  raise ValueError
 return D,a,W,conv
def sym_norm(Tcoeff,G,cov):
 if not Tcoeff:return Fr(0)
 Ds,s,W,conv=cov;k=len(next(iter(Tcoeff)));n=k+G
 assert all(len(t)==k for t in Tcoeff)
 den=lcm(*(x.denominator for x in Tcoeff.values()))
 def mult(t):return factorial(len(t))//prod(factorial(q)for q in Counter(t).values())
 def C(t):return tuple(sum(W[i][j]for i in t)for j in range(3))
 def S(t):return prod(s[i]for i in t)
 def minus(q):return tuple(-a for a in q)
 coeff={t:int(den*v)for t,v in Tcoeff.items()} # per ordered T
 total=0;records=[]
 for j in range(min(k,G)+1):
  if j==0:
   val=sum(c*c*mult(t)*S(t)*conv(G,minus(C(t)))for t,c in coeff.items())
  else:
   blocks=defaultdict(lambda:defaultdict(int))
   for t,c in coeff.items():
    opts=set(tuple(t[i]for i in ids)for ids in __import__('itertools').combinations(range(k),j))
    for A in opts:
     U=list(t)
     for i in A:U.remove(i)
     U=tuple(U);blocks[U][C(A)]+=c*mult(A)*S(A)
   val=0
   for U,H in blocks.items():
    sh=minus(C(U));weight=mult(U)*S(U);z=0
    if G==j:
     for q,v in H.items():z+=v*H.get(tuple(sh[i]-q[i]for i in range(3)),0)
    else:
     for q,v in H.items():
      q0=tuple(sh[i]-q[i]for i in range(3))
      for p,w in H.items():z+=v*w*conv(G-j,tuple(q0[i]-p[i]for i in range(3)))
    val+=weight*z
  total+=comb(G,j)*comb(k,j)*val
  records.append(dict(swapped=j,signed_integer_bits=abs(val).bit_length(),sign=(val>0)-(val<0)))
 assert total>=0
 return Fr(factorial(n)*total,comb(n,G)*den**2*Ds**n),records

def residual_coeff(ctx,Q,n):
 M,ex,K,m,s,S2,neg,*_=ctx;u=Fr(5,3);r=Fr(str(PARAM[5][0]));S=sum(s);ell=m-r-u*S/2
 Fp={t:-c/sum(Fr(K[k])+m for k in t)for t,c in Q.items()if len(t)==n}
 r0=defaultdict(Fr);r1=defaultdict(Fr);R=defaultdict(Fr)
 for t,c in Fp.items():
  for p,mul in Counter(t).items():
   T=list(t);T.remove(p);T=tuple(T);d=c*mul
   r0[T]+=-u*d/6
   R[t]+=ell*d
   if neg(p) in T:
    rr=list(T);rr.remove(neg(p));R[tuple(rr)]+=ell*d*T.count(neg(p))*s[p]
   for j,q in enumerate(T):r1[T[:j]+T[j+1:]]+=-u/2*d*s[q]
   for j,k in __import__('itertools').combinations(range(len(T)),2):
    q,l=T[j],T[k];v=M.idx.get(tuple(int(M.keys[p,i]+M.keys[q,i]+M.keys[l,i])for i in range(3)))
    if v is not None:R[tuple(sorted(tuple(T[a]for a in range(len(T))if a not in (j,k))+(v,)))]+=-u*d*s[q]*s[l]
   for j,k,h in __import__('itertools').combinations(range(len(T)),3):
    q,l,v=T[j],T[k],T[h]
    if all(M.keys[p,i]+M.keys[q,i]+M.keys[l,i]+M.keys[v,i]==0 for i in range(3)):
     R[tuple(T[a]for a in range(len(T))if a not in (j,k,h))]+=-u*d*s[q]*s[l]*s[v]
 def normed(D):
  return {t:z*Fr(prod(factorial(v)for v in Counter(t).values()),factorial(len(t)))for t,z in D.items()if z}
 return normed(r0),normed(r1),{t:z for t,z in R.items()if z}
def toy():
 # 1D Fourier labels -1,0,1 with exact rational covariance and arbitrary signed T coefficients.
 W=[(-1,0,0),(0,0,0),(1,0,0)];s=[2,3,2];Ds=5
 @lru_cache(None)
 def conv(n,q):
  if n==0:return int(q==(0,0,0))
  return sum(s[i]*conv(n-1,tuple(q[j]-w[j]for j in range(3)))for i,w in enumerate(W))
 cov=(Ds,s,W,conv)
 for G in (2,3):
  for k in (1,2,3):
   from itertools import product
   from collections import Counter
   D={t:Fr(1+((sum(t)*7)%5),2+len(set(t))) * (-1)**sum(t)for t in __import__('itertools').combinations_with_replacement(range(3),k)}
   out=defaultdict(Fr)
   for T in product(range(3),repeat=k):
    for L in product(range(3),repeat=G):
     if sum(W[i][0]for i in T+L):continue
     out[tuple(sorted(T+L))]+=D[tuple(sorted(T))]
   exact=sum(v*v*prod(Fr(s[i],Ds)for i in t)*prod(factorial(q)for q in Counter(t).values())for t,v in out.items())
   z,_=sym_norm(D,G,cov);assert z==exact,(G,k,z,exact)
 return True
def main():
 assert toy()
 ctx=context();cov=integer_cov(ctx);den=prod(ctx[5]);rows=[]
 for held in (0,1):
  for pair in range(3):
   P,_=build(ctx,held,pair);Q=wick(ctx,P);parts=defaultdict(lambda:I(0));mean=I(0);rec=[]
   for n in (2,4,6):
    f0,f1,R=residual_coeff(ctx,Q,n);z0,r0=sym_norm(f0,3,cov);z1,r1=sym_norm(f1,2,cov)
    a0=iv.sqrt(ii(z0/den));a1=iv.sqrt(ii(z1/den));parts[n+2]+=a0;parts[n]+=a1
    rhs=defaultdict(Fr)
    for t,z in R.items():
     if t:rhs[len(t)]+=z*z*prod(ctx[4][i]for i in t)*prod(factorial(v)for v in Counter(t).values())/den
    for k,v in rhs.items():parts[k]+=iv.sqrt(ii(v))
    mean+=ii(R.get((),0))/iv.sqrt(ii(den))
    rr=dict(n=n,exact_r0_L2_upper=up(a0),exact_r1_L2_upper=up(a1),overlaps_r0=r0,overlaps_r1=r1,other={str(k):up(ii(v))for k,v in rhs.items()})
    rec.append(rr);print(held,pair,rr,flush=True)
   sigma=iv.sqrt(sum(v*v for v in parts.values()));mu=ii(Q.get((),0))/iv.sqrt(ii(den))-mean
   row=dict(held=held,pair=[2,4,5][pair],by_degree=rec,residual_sd_upper=up(sigma),actual_mean_interval=[lo(mu-I('1.428480474')*sigma),up(mu+I('1.428480474')*sigma)],corrected_mean_interval=[lo(mu),up(mu)])
   rows.append(row);print('TOTAL',row,flush=True);(HERE/'R5_PASSIVE_WEAK_C_POISSON_SYM_TENSOR.json').write_text(json.dumps(dict(scope='exact integer overlap-class symmetric tensor norms for actual Gaussian Poisson defect r0/1, signed mean and true even passive density CV transfer',toy_checks=6,rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
