"""Exact rational Gaussian Wick moment of simple OU weak C, full physical orbit.
R5 calibrated even passive only. No physical data. CP polynomial coefficients
freeze same old 21 high cubic dual; exact reference camera OU parameters.
"""
from passive_conditional_dual_shell_R5 import *
from fractions import Fraction as Fr
from itertools import permutations,product
from collections import defaultdict,Counter
from functools import lru_cache
from math import factorial,prod
from mpmath import iv
iv.dps=50;I=iv.mpf
def ii(x):return I(x.numerator)/x.denominator
def up(x):return __import__('math').nextafter(float(x.b),float('inf'))
def lo(x):return __import__('math').nextafter(float(x.a),-float('inf'))
def be(x):return Fr(float(x))

def context(R=5):
 M=FieldStrang(R,PARAM[R][0],0,H).model
 pre=list(setup(M));ip,iq,il=pre[:3];pre[3]=pre[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:];ex=expanded(M,pre)
 K=[int(x)for x in M.K];m=Fr(6547816333015511,2251799813685248);s=[1/(Fr(k)+m) for k in K]
 S2=[be(z)**2 for z in S]
 neg=lambda i:M.N-1-i
 old=json.loads((HERE/'fn_history_signed_conditional/R5_SIGNED_NEUTRAL_RESIDUAL_NOMINAL.json').read_text())['records']
 rots=[]
 for p in permutations(range(3)):
  for sg in product((-1,1),repeat=3):
   mat=np.eye(3,dtype=int)[list(p)]*np.array(sg)[:,None];rots.append(tuple(M.idx[tuple(mat@np.array(q))]for q in CAM['B']))
 assert len(rots)==48 and len(set(rots))==24
 return M,ex,K,m,s,S2,neg,old,rots

def build(ctx,held,pair):
 M,ex,K,m,s,S2,neg,old,rots=ctx;ip,iq,il,C,starts,A=ex
 beta=[be(x)for x in old[held]['beta']];assert len(beta)==len(C)
 g=be(M.g)
 # Exact binary trial gradient coeff; quadratic physical drive g*(Kq+Kl−Kp)/2.
 @lru_cache(None)
 def V(p):
  out=defaultdict(Fr)
  for z in range(int(starts[p]),int(starts[p+1])if p+1<len(starts)else len(ip)):
   q,l=int(iq[z]),int(il[z]);v=g*Fr(K[q]+K[l]-K[p],2)
   if q==M.i0 or l==M.i0:continue
   cp=Fr(K[q]+K[l]-K[p],2)
   cq=Fr(K[p]+K[l]-K[q],2)
   cl=Fr(K[p]+K[q]-K[l],2)
   lam=lambda k:Fr(K[k])+m
   v-=g*(lam(p)*cp+lam(q)*cq+lam(l)*cl)/(lam(p)+lam(q)+lam(l))
   out[tuple(sorted((q,l)))]+=v
  return {k:v for k,v in out.items()if v}
 # R5 B closure [-1,1,1], exact OU scalar control constants.
 rad=pair;rates=[Fr(K[q])+m for q in rots[0]];omega=sum(rates);a=(omega-2*rates[rad])/(omega+2*rates[rad]);D=1/(2*S2[rad]);b=4*D*(1+2*a)/omega
 P=defaultdict(Fr)
 def add(t,w,v):
  for z,c in V(v).items():P[tuple(sorted(t+z))]+=w*c
 for ro in rots:
  w=(neg(ro[0]),ro[1],ro[2]);wc=tuple(neg(p)for p in w)
  f=(ro[rad],neg(ro[rad]))
  # common factor 1/(S1*S2*S3), all coefficients below real rational
  for q in (w,wc):
   for i in range(3):
    others=q[:i]+q[i+1:]
    add(others,-b/96,q[i])
    add(f+others,(1-a)/(96*S2[rad]),q[i])
   add(q+(neg(ro[rad]),),-(1+a)/(96*S2[rad]),ro[rad])
   add(q+(ro[rad],),-(1+a)/(96*S2[rad]),neg(ro[rad]))
 P={k:v for k,v in P.items()if v}
 for t,c in P.items():
  assert P[tuple(sorted(neg(i)for i in t))]==c
  assert all(sum(M.keys[i,j]for i in t)==0 for j in range(3))
 return P,(a,b)

def wick(ctx,P):
 M,ex,K,m,s,S2,neg,*_=ctx
 @lru_cache(None)
 def W(t):
  if not t:return {():Fr(1)}
  p=t[0];r=defaultdict(Fr)
  for q,c in W(t[1:]).items():r[tuple(sorted((p,)+q))]+=c
  for j,i in enumerate(t[1:],1):
   if neg(p)==i:
    for q,c in W(t[1:j]+t[j+1:]).items():r[q]+=c*s[p]
  return dict(r)
 Q=defaultdict(Fr)
 for t,c in P.items():
  for u,b in W(t).items():Q[u]+=c*b
 return {t:c for t,c in Q.items()if c}
def moments(ctx,Q):
 M,ex,K,m,s,S2,neg,*_=ctx;den=prod(S2);parts=defaultdict(Fr)
 for t,c in Q.items():
  if not t:continue
  assert Q[tuple(sorted(neg(i)for i in t))]==c
  parts[len(t)]+=c*c*prod(s[i]for i in t)*prod(factorial(z)for z in Counter(t).values())/den
 mean=ii(Q.get((),0))/iv.sqrt(ii(den));sigma=iv.sqrt(ii(sum(parts.values())))
 return dict(mean_lower=lo(mean),mean_upper=up(mean),sd_upper=up(sigma),variance_by_degree={str(k):up(ii(v))for k,v in parts.items()},wick_count=len(Q),actual_Gibbs_mean_interval_from_CV=[lo(mean-I('1.428480474')*sigma),up(mean+I('1.428480474')*sigma)])

def fixture(ctx,P,held,pair):
 M,ex,K,m,s,S2,neg,old,rots=ctx;z0=np.arange(M.N)-M.i0;z=(.02*np.cos(z0*.713)+.016j*np.sin(z0*.317))[None];z[:,M.i0]=.11
 B=drift(M,z);P0,A=decompose(M,z,B);_,G=get(M,z,ex);G=G[:,:len(ex[3]),:];G[:,:,M.i0]=0.;V=A+np.einsum('nki,k->ni',G,np.array(old[held]['beta']))
 # evaluate all48 physical group from actual mode maps.
 vals=[]
 for p in permutations(range(3)):
  for sg in product((-1,1),repeat=3):
   mat=np.eye(3,dtype=int)[list(p)]*np.array(sg)[:,None];rid=np.array([M.idx[tuple(mat@q)]for q in M.keys])
   k=[2,4,5][pair];v=evaluate(M,z[:,rid],(P0+V)[:,rid],'B')[0,k,1]-evaluate(M,z[:,rid],P0[:,rid],'B')[0,k,1];vals.append(v)
 x=z[0];a=sum(float(c)*np.prod(x[list(t)])for t,c in P.items())/np.sqrt(float(prod(S2)));err=abs(a-complex(np.mean(vals)))
 assert err<1e-10,(held,pair,a,np.mean(vals),err)
 return float(err)
# Native sym overlap same polynomial operator. New fixed analytic trial, not a fit.
from passive_R5_weak_C_sym_native import residual_coeff,native_norm
def run():
 ctx=context();den=prod(ctx[5]);rows=[]
 for p in (0,1,2):
  P,par=build(ctx,0,p);Q=wick(ctx,P);g= moments(ctx,Q);parts=defaultdict(lambda:I(0));mean=I(0);rec=[]
  for n in (2,4,6):
   f0,f1,R=residual_coeff(ctx,Q,n);a0,r0=native_norm(ctx,f0,3);a1,r1=native_norm(ctx,f1,2);parts[n+2]+=a0;parts[n]+=a1
   rhs=defaultdict(Fr)
   for t,z in R.items():
    if t:rhs[len(t)]+=z*z*prod(ctx[4][i]for i in t)*prod(factorial(v)for v in Counter(t).values())/den
   for k,v in rhs.items():parts[k]+=iv.sqrt(ii(v))
   mean+=ii(R.get((),0))/iv.sqrt(ii(den));print(p,n,up(a0),up(a1),flush=True)
  sigma=iv.sqrt(sum(v*v for v in parts.values()));mu=ii(Q.get((),0))/iv.sqrt(ii(den))-mean
  row=dict(pair=[2,4,5][p],gaussian=g,residual_sd_upper=up(sigma),corrected_mean_interval=[lo(mu),up(mu)],actual_C_interval_candidate=[lo(mu-I('.673630945581')*sigma-I('1e-11')),up(mu+I('.673630945581')*sigma+I('1e-11'))])
  rows.append(row);print(row,flush=True);(HERE/'R5_PASSIVE_C_GAUSSIAN_HODGE_TRIAL.json').write_text(json.dumps(dict(scope='fixed high-only Gaussian solenoidal analytic trial C, static mean; signed cross separate, parameter fixture pending',rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
