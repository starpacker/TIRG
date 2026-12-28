"""Independent exact finite toy combinatorial checks, actual R5 deterministic
polynomial identity checks. No physical acquisition and no random trajectory."""
import numpy as np,json,itertools,math
from fractions import Fraction as F
from collections import defaultdict
from gaussian_chaos_nominal import *
from connected_graph_bound_preflight import diagrams

def toy():
 # Tiny complete nonzero real Fourier sphere; arbitrary inversion-symmetric
 # c(k,l) and Gaussian covariance rational, not actual physical source.
 W=[(i,j,k)for i,j,k in itertools.product(range(-1,2),repeat=3)if 0<i*i+j*j+k*k<=1]
 K=[sum(t*t for t in k)for k in W];s=[F(1,a+2)for a in K];ix={k:i for i,k in enumerate(W)};n0=len(W)
 def add(*z):return tuple(sum(v[i]for v in z)for i in range(3))
 neg=lambda k:tuple(-x for x in k)
 c=[[F(sum(a*b for a,b in zip(q,p)),7)+F(sum(abs(a+b)for a,b in zip(q,p)),3) for p in W]for q in W]
 res=[]
 for d in (4,5):
  rows=[]
  for tup in itertools.product(range(n0),repeat=d-1):
   k=ix.get(neg(add(*(W[i]for i in tup))))
   if k is None:continue
   t=tup+(k,);pairs=list(itertools.combinations(range(d),2));v=sum(c[t[i]][t[j]]for i,j in pairs)/len(pairs);w=math.prod(s[i]for i in t)
   rows.append((t,v,w))
  v0=sum(v*v*w for _,v,w in rows)
  U2=sum(c[t[0]][t[1]]**2*w for t,v,w in rows);U1=sum(c[t[0]][t[1]]*c[t[0]][t[2]]*w for t,v,w in rows);U0=sum(c[t[0]][t[1]]*c[t[2]][t[3]]*w for t,v,w in rows)
  assert v0==(U2+2*(d-2)*U1+math.comb(d-2,2)*U0)/math.comb(d,2)
  # Trace identity with 2 and 3 free high legs.
  T0=sum(s[q]*c[q][ix[neg(W[q])]]for q in range(n0));Tsum=sum(s); cs=[sum(s[q]*c[q][k]for q in range(n0))for k in range(n0)]
  for t in {row[0][2:]for row in rows}:
   ref=F(0)
   for q in range(n0):
    z=(q,ix[neg(W[q])])+t
    ref+=s[q]*sum(c[z[i]][z[j]]for i,j in itertools.combinations(range(d),2))/math.comb(d,2)
   est=(T0+2*sum(cs[k]for k in t)+Tsum*sum(c[t[i]][t[j]]for i,j in itertools.combinations(range(d-2),2)))/math.comb(d,2)
   assert ref==est
  # Block Gram exact contractions and norm, independently from direct row tensors.
  A=defaultdict(dict)
  for t,v,w in rows:A[t[:2]][t[2:]]=v
  C2=F(0)
  for a,b in itertools.product(A,repeat=2):
   if add(*(W[i]for i in a))!=add(*(W[i]for i in b)):continue
   z=sum(v*A[b].get(t,F(0))*math.prod(s[i]for i in t)for t,v in A[a].items())
   C2+=z*z*math.prod(s[i]for i in a+b)
  # Alternative sparse factor representation of right pairs/triples.
  estC=F(0)
  for a,b in itertools.product(A,repeat=2):
   tkey=add(*(W[i]for i in a))
   if tkey!=add(*(W[i]for i in b)):continue
   z=F(0)
   for t in A[a]:
    def coeff(q):
     vals=[c[q[0]][q[1]],sum(c[t[i]][t[j]]for i,j in itertools.combinations(range(d-2),2)),sum(c[qq][tt]for qq in q for tt in t)]
     return sum(vals)/math.comb(d,2)
    z+=coeff(a)*coeff(b)*math.prod(s[i]for i in t)
   estC+=z*z*math.prod(s[i]for i in a+b)
  assert C2==estC
  res.append(dict(d=d,neutral_count=len(rows),norm=str(v0),contraction2=str(C2)))
 return res
def diagram_toy():
 # For Wick H_n of one real N(0,1), exact polynomial moments and diagram count.
 from numpy.polynomial.hermite_e import herme2poly
 total=0
 for ds in itertools.product(range(2,6),repeat=4):
  poly=np.array([1.])
  for d in ds:
   z=np.zeros(d+1);z[-1]=1.;poly=np.convolve(poly,herme2poly(z))
  actual=round(sum(a*wk(i,1.)for i,a in enumerate(poly)))
  disc=sum(math.factorial(ds[i])*math.factorial(ds[k])for (i,j,k,l)in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]if ds[i]==ds[j]and ds[k]==ds[l])
  count=sum(c for es,c in diagrams(ds))
  assert actual==disc+count,(ds,actual,disc,count)
  total+=1
 return total
def actual_identity(beta,w):
 # Direct true passive drift evaluated only on 3 deterministic states (not simulations).
 v0=np.arange(M.N)-M.i0;X=np.empty((3,M.N),complex)
 for j in range(3):
  X[j]=(.002*(j+1)*np.cos(v0*(.13+.07*j))+.003j*np.sin(v0*(.17+.03*j)));X[j,M.i0]=.2+.5*j
 # source C and true direct residual
 bb=drift(M,X);P,A=decompose(M,X,bb);pre=list(setup(M));ip,iq,il=pre[:3];pre[3]=pre[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:];ex0=expanded(M,pre)
 _,G=get(M,X,ex0);G=G[:,:len(ex0[3]),:];G[:,:,M.i0]=0
 C=A+np.einsum('nki,k->ni',G,beta);x=X[:,M.i0].real
 wval=w[0]+w[1]*x*x+w[2]*x**4
 raw=-np.einsum('ni,ni->n',C,P.conj()).real+wval*P[:,M.i0].real
 c=coeff_matrix(beta);yy=X[:,pos];yyfull=X.copy();yyfull[:,M.i0]=0;F0=M.field(yyfull);Y2=M.modes(F0*F0);Y3=M.modes(F0**3)
 q2=np.sum((g*K[None,:]*(r*x[:,None]+u/6*x[:,None]**3)-u/2*x[:,None]*wval[:,None])*abs(yy)**2,axis=1)
 i,j=np.nonzero(np.all(abs(qsum)<=R,axis=-1));kk=np.array([modes.get(tuple(-qsum[a,b]),-1)for a,b in zip(i,j)]);ok=kk>=0;i=i[ok];j=j[ok];kk=kk[ok]
 prod=(yy[:,i]*yy[:,j]*yy[:,kk]).real
 cip=c[i,j];cjq=c[j,kk];ckp=c[kk,i];sm=cip+cjq+ckp
 q3=np.sum(prod*((cip*(K[kk]+r)+cjq*(K[i]+r)+ckp*(K[j]+r))[None,:]/3+u/6*x[:,None]**2*sm[None,:]-u/6*wval[:,None]),axis=1)
 K4=np.einsum('ni,ni->n',C,Y2.conj()).real;K5=np.einsum('ni,ni->n',C,Y3.conj()).real
 recon=q2+q3+u/2*x*K4+u/6*K5-wval*(r*x+u/6*x**3)
 return float(np.max(abs(recon-raw)))

if __name__=='__main__':
 old=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json'))['roots'];wc=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots'];e=[]
 for i,a in enumerate(old):
  w=next(q['w_coeff']for q in wc if q['held']==i and q['config']=='energy'and q['reg']==.0001)
  e.append(actual_identity(np.asarray(a['beta']),np.asarray(w)))
 assert max(e)<1e-8,e
 o=dict(toy_exact=toy(),diagram_checks=diagram_toy(),actual_R5_deterministic_source_identity_error=e)
 print(o);(OUT/'A_W_ALGEBRA_AUDIT.json').write_text(json.dumps(o,indent=2)+'\n')
