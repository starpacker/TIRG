from pathlib import Path
import sys,json,math,hashlib
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import permutations,product
from mpmath import iv
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P.parent/'fn_field_R5_primal'))
from hodge_fourth import graphs,toy,I,U
from r3_prepare import M,N,m,r,u,g,s,W,K,ix,neg,ctx,build,ss,rots
from passive_R5_weak_C_gaussian_hodge import ii
import numpy as np
from passive_conditional_high_dual_qmc import drift,decompose,evaluate,CAM
iv.dps=60
def up(z):return math.nextafter(float(z.b),math.inf)
def lo(z):return math.nextafter(float(z.a),-math.inf)
D={int(k):I(v)for k,v in json.load(open(P/'DENSITY.json'),parse_float=str)['D'].items()}
# Geometry/matching exact audit
seen=set()
for ln in (P/'REPS.txt').read_text().splitlines():
 p=tuple(map(int,ln.split()));rr={tuple(a*b for a,b in zip(q,z))for q in permutations(p)for z in product((-1,1),repeat=3)}
 assert not (seen&rr);seen|=rr
assert seen==set(W)-{(0,0,0)}
assert tuple(map(F,(P/'PARAM.txt').read_text().split()))[:6]==tuple([m,r,u]+ss)
# Actual high Gaussian solenoidal V coefficients and exact Gaussian norm.
def vk(p,q,l):
 cp=F(K[q]+K[l]-K[p],2);cq=F(K[p]+K[l]-K[q],2);cl=F(K[p]+K[q]-K[l],2)
 z=g*cp
 if q!=M.i0 and l!=M.i0:
  la,lb,lc=[F(K[k])+m for k in (p,q,l)]
  z-=g*(la*cp+lb*cq+lc*cl)/(la+lb+lc)
 return z
Vs=defaultdict(dict)
for p in range(N):
 if p==M.i0:continue
 for q in range(N):
  l=ix.get(tuple(a-b for a,b in zip(W[p],W[q])))
  if l is not None:
   z=vk(p,q,l)
   if z:Vs[p][q,l]=z
assert all(v==Vs[p][l,q]for p,d in Vs.items()for (q,l),v in d.items())
VG2=2*sum(c*c*s[q]*s[l]for d in Vs.values()for(q,l),c in d.items())
Vupper=3*iv.sqrt(D[2]*ii(VG2))
# Native rate bridge on actual frozen polynomial, independent test of full orbit.
X=(.021*np.cos((np.arange(N)-M.i0)*.417)+.017j*np.sin((np.arange(N)-M.i0)*.721))[None];X[:,M.i0]=.11
V=np.zeros_like(X)
for p,d in Vs.items():V[:,p]=sum(float(c)*X[:,q]*X[:,l]for(q,l),c in d.items())
P0,_=decompose(M,X,drift(M,X));fixtures=[]
for pair,k in enumerate((2,4,5)):
 raw,_=build(ctx,0,pair);want=sum(float(c)*np.prod(X[0,list(t)])for t,c in raw.items())/math.prod(map(float,ss))
 vals=[]
 for t in permutations(range(3)):
  for sg in product((-1,1),repeat=3):
   rid=np.array([ix[tuple(sg[j]*q[t[j]]for j in range(3))]for q in W])
   vals.append(evaluate(M,X[:,rid],(P0+V)[:,rid],'B')[0,k,1]-evaluate(M,X[:,rid],P0[:,rid],'B')[0,k,1])
 err=abs(complex(np.mean(vals))-want);assert err<1e-10,(pair,err,want,np.mean(vals));fixtures.append(float(err))
# Direct Hodge 2form polynomial exact coefficient conversion guard.
for i in range(3):
 dec={(tuple(map(int,z.split()[:-1]))):F(z.split()[-1])for z in (P/f'HODGE_B{i}.txt').read_text().splitlines()[1:]}
 ex={tuple(map(int,z.split()[:-2])):F(*map(int,z.split()[-2:]))for z in (P/f'HODGE_B{i}_RATIONAL.txt').read_text().splitlines()[1:]}
 assert set(dec)==set(ex)and all(abs(dec[k]-v)<=abs(v)*F(1,10**50)for k,v in ex.items())
# Directed charge-cut fourth moment bound, all full orbits covered.
def norms(j):
 Z={q['degree']:[I(x)for x in q['source_cut_block_square_sum']]for q in j['chaos']}
 L2=iv.sqrt(sum(I(q['variance_upper'])for q in j['chaos']));m4,n=graphs(Z);L4=iv.sqrt(iv.sqrt(m4));R={q:up(iv.sqrt(d)*iv.exp((1-I(2)/q)*iv.ln(L2)+I(2)/q*iv.ln(L4)))for q,d in D.items()}
 return dict(Gaussian_L2=up(L2),Gaussian_L4=up(L4),bounds=R,best=min(R.values()),graphs=n)
As=[norms(j)for j in json.load(open(P/'A.json'),parse_float=str)['rows']]
Bs=[norms(json.load(open(P/f'B{i}.json'),parse_float=str))for i in range(3)]
low=json.load(open(P/'R3_BINARY_BBAR_ERROR_TIGHT.json'),parse_float=str)['rows'];C=json.load(open(P/'C_BOUND.json'),parse_float=str)['rows']
bridge=json.load(open(P/'HODGE_RATE_BRIDGE.json'),parse_float=str)['rows'];rows=[]
for root in (0,1):
 a=iv.sqrt(I(As[root]['best'])**2+I(low[root]['low_true_best'])**2)
 for i,pair in enumerate((2,4,5)):
  b=I(Bs[i]['best'])+I(bridge[i]['Wdiff_Gibbs_L2_upper']);ratefee=Vupper*I(bridge[i]['Wdiff_Gibbs_L2_upper']);fee=a*b+ratefee
  c0,c1=map(I,C[i]['interval']);bracket=[lo(c0-fee),up(c1+fee)]
  rows.append(dict(root=root,pair=pair,Y_true_upper=up(a),Z_true_upper=up(b),native_rate_bridge_fee=up(ratefee),signed_inverse_abs_fee=up(a*b),C_new_ideal=C[i]['interval'],K_interval=bracket,sign_excluded=bracket[0]*bracket[1]>0))
  print(root,pair,bracket,'fee',up(fee),flush=True)
out=dict(scope='strict finite R3 calibrated even passive weak B coefficient bilinear; actual binary Gibbs and camera parameter algebra; not active KL or theta',covered_high_modes=len(seen),C_native_fixture_error=fixtures,Vsol_gaussian_L2_upper=up(iv.sqrt(ii(VG2))),Vsol_true_L2_upper=up(Vupper),graph_toy=toy(),A=As,B=Bs,rows=rows)
(P/'R3_FULL_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
