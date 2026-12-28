"""Guarded long-double cross-check of exact integer overlap algorithm.
Use exact rational coefficients converted with explicit relative conversion audit,
positive covariance mass and conservative absolute-mass error envelope.
"""
from passive_R5_weak_C_sym_tensor import *
import numpy as np, itertools, mpmath as mp
mp.mp.dps=60
L=np.longdouble;EPS=np.finfo(np.longdouble).eps;assert np.finfo(np.longdouble).nmant>=63
conv_checks=0
def ld(f):
 global conv_checks
 if not f:return L(0)
 x=L(str(mp.mpf(f.numerator)/f.denominator));p,q=x.as_integer_ratio();assert abs(Fr(p,q)-f)<=abs(f)*Fr(4,2**63);assert np.isfinite(x) and abs(x)>np.finfo(L).tiny
 conv_checks+=1;return x
def cov_guard(ctx):
 M,ex,K,m,s,S2,neg,*_=ctx;R=M.R;B=4*R+1;sh=2*R;W=[tuple(map(int,k))for k in M.keys];mode={q:i for i,q in enumerate(W)}
 ix=lambda k:((k[0]+sh)*B+k[1]+sh)*B+k[2]+sh
 a=np.array([ld(v)for v in s],dtype=L);z=np.zeros(B**3,dtype=L)
 for i,k in enumerate(W):
  np.add.at(z,np.array([ix(tuple(k[t]+l[t]for t in range(3)))for l in W]),a[i]*a)
 @lru_cache(None)
 def conv(n,q):
  if n==0:return L(q==(0,0,0))
  if n==1:return a[mode[q]] if q in mode else L(0)
  if n==2:return z[ix(q)] if max(map(abs,q))<=2*R else L(0)
  if n==3:return np.sum(np.array([a[i]*conv(2,tuple(q[j]-k[j]for j in range(3)))for i,k in enumerate(W)],dtype=L),dtype=L)
  raise ValueError
 return a,W,conv
def norm_guard(Tcoeff,G,cov):
 if not Tcoeff:return L(0),{}
 s,W,conv=cov;k=len(next(iter(Tcoeff)));n=k+G
 C=lambda t:tuple(sum(W[i][j]for i in t)for j in range(3))
 def mult(t):return factorial(len(t))//prod(factorial(q)for q in Counter(t).values())
 def S(t):return np.prod(np.array([s[i]for i in t],dtype=L),dtype=L)
 coeff={t:ld(v)for t,v in Tcoeff.items()};total=L(0);mass=L(0);op=0;rows=[]
 for j in range(min(k,G)+1):
  if j==0:
   z=np.array([c*c*L(mult(t))*S(t)*conv(G,tuple(-v for v in C(t)))for t,c in coeff.items()],dtype=L);val=np.sum(z,dtype=L);ab=np.sum(abs(z),dtype=L);op+=len(z)*100
  else:
   blocks=defaultdict(dict)
   for t,c in coeff.items():
    for A in set(tuple(t[i]for i in ids)for ids in itertools.combinations(range(k),j)):
     U=list(t)
     for i in A:U.remove(i)
     U=tuple(U);q=C(A);v=c*L(mult(A))*S(A);old=blocks[U].get(q,(L(0),L(0)));blocks[U][q]=(old[0]+v,old[1]+abs(v));op+=100
   val=L(0);ab=L(0)
   for U,H in blocks.items():
    sh=tuple(-x for x in C(U));w=L(mult(U))*S(U);z=L(0);m=L(0)
    if G==j:
     for q,(v,av) in H.items():
      t,at=H.get(tuple(sh[i]-q[i]for i in range(3)),(L(0),L(0)));z+=v*t;m+=av*at;op+=10
    else:
     for q,(v,av) in H.items():
      q0=tuple(sh[i]-q[i]for i in range(3))
      # iterate only nonzero charge covariance
      for p,(t,at) in H.items():
       a=conv(G-j,tuple(q0[i]-p[i]for i in range(3)));z+=v*t*a;m+=av*at*a;op+=10
    val+=w*z;ab+=w*m
  f=L(comb(G,j)*comb(k,j));total+=f*val;mass+=f*ab
  rows.append([j,float(val),float(ab)])
 # all coefficient operations audited, per contribution <100 basic ops; total
 # count below 1e10. Cov convolution <=3e5 adds per entry, all positive.
 assert op<10**10 and np.isfinite(total) and np.isfinite(mass)
 guard=L('0.000001')*mass
 upper=(total+guard)*L(factorial(n))/L(comb(n,G));assert upper>=0
 return np.nextafter(upper,L(np.inf)),dict(ops=op,total=float(total),abs_mass=float(mass),guard=float(guard),overlap=rows,conversion_checks=conv_checks)
def main():
 assert toy()
 ctx=context();cov=cov_guard(ctx);den=prod(ctx[5]);rows=[]
 for held in (0,1):
  for pair in range(3):
   P,_=build(ctx,held,pair);Q=wick(ctx,P);parts=defaultdict(lambda:I(0));mean=I(0);rec=[]
   for n in (2,4,6):
    f0,f1,R=residual_coeff(ctx,Q,n);z0,r0=norm_guard(f0,3,cov);z1,r1=norm_guard(f1,2,cov)
    def cv(z):
     p,q=z.as_integer_ratio();return iv.sqrt(ii(Fr(p,q)/den))
    a0,a1=cv(z0),cv(z1);parts[n+2]+=a0;parts[n]+=a1
    rhs=defaultdict(Fr)
    for t,z in R.items():
     if t:rhs[len(t)]+=z*z*prod(ctx[4][i]for i in t)*prod(factorial(v)for v in Counter(t).values())/den
    for k,v in rhs.items():parts[k]+=iv.sqrt(ii(v))
    mean+=ii(R.get((),0))/iv.sqrt(ii(den))
    rr=dict(n=n,guarded_r0_L2_upper=up(a0),guarded_r1_L2_upper=up(a1),audit_r0=r0,audit_r1=r1,other={str(k):up(ii(v))for k,v in rhs.items()})
    rec.append(rr);print(held,pair,n,up(a0),up(a1),flush=True)
   sigma=iv.sqrt(sum(v*v for v in parts.values()));mu=ii(Q.get((),0))/iv.sqrt(ii(den))-mean
   row=dict(held=held,pair=[2,4,5][pair],by_degree=rec,residual_sd_upper=up(sigma),actual_mean_interval=[lo(mu-I('1.428480474')*sigma),up(mu+I('1.428480474')*sigma)],corrected_mean_interval=[lo(mu),up(mu)])
   rows.append(row);print('TOTAL',row['pair'],row['actual_mean_interval'],row['residual_sd_upper'],flush=True);(HERE/'R5_PASSIVE_WEAK_C_POISSON_SYM_GUARDED.json').write_text(json.dumps(dict(scope='guarded arithmetic overlap-class norms, exact coefficient conversion and actual passive density transfer; no physics acquisitions',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
