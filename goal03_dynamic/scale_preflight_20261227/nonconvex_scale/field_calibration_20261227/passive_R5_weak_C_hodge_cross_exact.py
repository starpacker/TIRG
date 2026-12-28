"""Mixed appended-rank overlap norm of same-output Poisson residual chaos,
highest margin R5 Gaussian-solenoidal C, exact rational source coefficients.
Guarded signed pair terms, direct independent toy enumeration.
"""
from passive_R5_weak_C_gaussian_hodge import *
from passive_R5_weak_C_sym_native import residual_coeff,native_norm,sdec
from passive_R5_weak_C_sym_guarded import ld
import subprocess
def overlap(ctx,F,G,H,J,n):
 M,ex,K,m,s,S2,neg,*_=ctx
 data=[f'{M.N} {M.R} {n} {G} {J} {len(F)} {len(H)}']
 data+=[' '.join(map(str,[*map(int,w)]))+' '+sdec(v)for w,v in zip(M.keys,s)]
 data+=[' '.join(map(str,t))+' '+sdec(v)for t,v in F.items()]
 data+=[' '.join(map(str,t))+' '+sdec(v)for t,v in H.items()]
 for v in list(F.values())+list(H.values()):ld(v)
 z=subprocess.run([str(HERE/'passive_R5_weak_C_mixed_overlap')],input='\n'.join(data)+'\n',text=True,capture_output=True,check=True).stdout.splitlines()
 p=z[-1].split();assert p[0]=='FINAL'
 return I([p[1],p[2]])/ii(prod(S2)),dict(lower=p[1],upper=p[2],mass=p[3],ops=p[4],overlap=z[:-1])
def toy():
 # direct exact ordered tensor product vs mixed overlap on finite toy.
 from itertools import product,combinations_with_replacement
 W=[(-1,0,0),(0,0,0),(1,0,0)];s=[Fr(2,5),Fr(3,5),Fr(2,5)]
 for n,G,J in [(3,2,1),(4,3,2),(4,2,0),(5,3,2),(5,3,0),(6,3,2)]:
  F={t:Fr(1+((sum(t)*7)%5),2+len(set(t)))*(-1)**sum(t)for t in combinations_with_replacement(range(3),n-G)}
  H={t:Fr(1+((sum(t)*3)%7),2+len(set(t)))*(-1)**(sum(t)+len(set(t)))for t in combinations_with_replacement(range(3),n-J)}
  def build(F,G):
   out=defaultdict(Fr)
   for T in product(range(3),repeat=n-G):
    for L in product(range(3),repeat=G):
     if sum(W[i][0]for i in T+L):continue
     out[tuple(sorted(T+L))]+=F[tuple(sorted(T))]
   return out
  A=build(F,G);B=build(H,J)
  exact=sum(v*B.get(t,0)*prod(s[i]for i in t)*prod(factorial(z)for z in Counter(t).values())for t,v in A.items())
  data=[f'3 1 {n} {G} {J} {len(F)} {len(H)}']+[' '.join(map(str,w))+' '+sdec(v)for w,v in zip(W,s)]+[' '.join(map(str,t))+' '+sdec(v)for t,v in F.items()]+[' '.join(map(str,t))+' '+sdec(v)for t,v in H.items()]
  z=subprocess.run([str(HERE/'passive_R5_weak_C_mixed_overlap')],input='\n'.join(data)+'\n',text=True,capture_output=True,check=True).stdout.splitlines()[-1].split()
  assert Fr(z[1])<=exact<=Fr(z[2]),(n,G,J,exact,z)
 return True
def run():
 assert toy();ctx=context();den=prod(ctx[5]);rows=[]
 for pair in (0,1): # p2 and p4 unresolved, p5 already strict
  P,_=build(ctx,0,pair);Q=wick(ctx,P);components=defaultdict(list);mean=I(0);RR=defaultdict(Fr)
  for n in (2,4,6):
   f0,f1,R=residual_coeff(ctx,Q,n);components[n+2].append((3,f0));components[n].append((2,f1))
   for t,z in R.items():RR[t]+=z
  mean=ii(RR.get((),0))/iv.sqrt(ii(den))
  for n in sorted(set(map(len,RR))-{0}):
   R={t:z*Fr(prod(factorial(v)for v in Counter(t).values()),factorial(n))for t,z in RR.items()if len(t)==n and z}
   if R:components[n].append((0,R))
  v=I(0);records=[]
  for n,ls0 in sorted(components.items()):
   d=I(0);rec=[]
   for G,F in ls0:
    if G:
     a,_=native_norm(ctx,F,G);var=a*a
    else:
     var=ii(sum(z*z*factorial(n)*Fr(factorial(n),prod(factorial(w)for w in Counter(t).values()))*prod(ctx[4][i]for i in t)for t,z in F.items())/den)
    d+=var;rec.append(dict(type='diag',rank=G,variance_upper=up(var)))
   for i,(G,F)in enumerate(ls0):
    for J,H in ls0[i+1:]:
     c,a=overlap(ctx,F,G,H,J,n);d+=2*c;rec.append(dict(type='cross',ranks=[G,J],interval=[lo(c),up(c)],audit=a))
   assert float(d.b)>=0;v+=I([0,d.b]);records.append(dict(n=n,variance_upper=up(d),components=rec));print(pair,n,up(d),flush=True)
  sigma=iv.sqrt(v);mu=ii(Q.get((),0))/iv.sqrt(ii(den))-mean;row=dict(pair=[2,4,5][pair],variance_upper=up(v),sd_upper=up(sigma),corrected_mean_interval=[lo(mu),up(mu)],actual_C_interval_candidate=[lo(mu-I('.673630945581')*sigma-I('1e-11')),up(mu+I('.673630945581')*sigma+I('1e-11'))],by_degree=records)
  rows.append(row);print('TOTAL',row['pair'],row['sd_upper'],row['actual_C_interval_candidate'],flush=True);(HERE/'R5_PASSIVE_C_HODGE_MIXED_OVERLAP.json').write_text(json.dumps(dict(scope='actual static C control with signed overlap cross across appended ranks; no inverse cross residual paid',toy_checks=6,rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
