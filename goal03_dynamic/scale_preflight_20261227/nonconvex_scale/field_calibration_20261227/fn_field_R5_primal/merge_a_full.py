"""Exact positive charge-block merge across disjoint cubic orbit reps."""
from pathlib import Path
from decimal import Decimal,localcontext,ROUND_CEILING
from collections import defaultdict
from itertools import permutations,product
from hashlib import sha256
import json
from hodge_fourth import graphs,I,U,iv
P=Path(__file__).parent;Q=P if (P/'POS1.block').is_file() else P.parent/'fn_history_signed_conditional/a_hodge_flux_v1/full_positive_orbits'
inputs=[(P,'A_REPS_ZERO_00','A_FULL_ZERO_00'),(P,'A_REPS_ZERO_01','A_FULL_ZERO_01'),(Q,'REPS_POS_1.txt','POS1'),(Q,'REPS_POS_2.txt','POS2')]
for name in ['a_full_orbit_blocks.cpp','PARAM.txt','A_MIX_ROOT0.txt','A_MIX_ROOT1.txt']:assert (P/name).read_bytes()==(Q/name).read_bytes(),name
def sha(x):return sha256(x.read_bytes()).hexdigest()
def orbit(p):return {tuple(a*b for a,b in zip(q,s))for q in permutations(p)for s in product((-1,1),repeat=3)}
seen=set();reps=[];pins=[]
with localcontext() as ctx:
 ctx.prec=100;ctx.rounding=ROUND_CEILING
 B=defaultdict(Decimal);V=defaultdict(Decimal)
 for D,rf,stem in inputs:
  O=set();rr=[]
  for l in (D/rf).read_text().splitlines():
   p=tuple(map(int,l.split()));o=orbit(p);assert not O&o;O|=o;rr.append(p)
  assert not seen&O;seen|=O;reps+=rr
  for l in (D/(stem+'.block')).read_text().splitlines():
   a,b,c,k,v=l.split();key=tuple(map(int,[a,b,c,k]));x=Decimal(v);assert x>=0;B[key]+=x
  data=json.loads((D/(stem+'.json')).read_text(),parse_float=Decimal)
  for q in data['rows']:
   j=q['root']
   for ch in q['chaos']:V[j,ch['degree']]+=ch['variance_upper']
  pins.append(dict(representatives=rr,orbit_size=len(O),rep_sha256=sha(D/rf),json_sha256=sha(D/(stem+'.json')),block_sha256=sha(D/(stem+'.block')),calls=data['calls']))
 assert len(reps)==26 and len(seen)==514 and seen=={p for p in product(range(-5,6),repeat=3)if 0<sum(x*x for x in p)<=25}
 S=defaultdict(Decimal);T=defaultdict(Decimal)
 for (j,n,r,k),v in B.items():S[j,n,r]+=v*v;T[j,n,r]+=v
 D={2:I('1.205727436382'),4:I('1.532160859907'),6:I('1.995267486160'),8:I('2.778613830253')};out=[]
 for j in range(2):
  z={};rows=[]
  for n in (2,4,6):
   v=V[j,n];cut=[v*v]+[S[j,n,r]*(1+Decimal('1e-18'))for r in range(1,n+1)]
   assert all(abs(T[j,n,r]-v)<Decimal('1e-6')*max(Decimal(1),v)for r in range(1,n+1))
   z[n]=[I(x)for x in cut];rows.append(dict(degree=n,variance_upper=str(v),source_cut_block_square_sum=[str(x)for x in cut]))
  lo2=iv.sqrt(sum(I(V[j,n])for n in (2,4,6)));m4,ng=graphs(z);L4=iv.sqrt(iv.sqrt(m4))
  tr={str(p):U(iv.sqrt(t)*iv.exp((1-I(2)/p)*iv.ln(lo2)+I(2)/p*iv.ln(L4)))for p,t in D.items()}
  out.append(dict(root=j,chaos=rows,Gaussian_high_vector_L2_upper=U(lo2),Gaussian_high_vector_L4_upper=U(L4),true_Gibbs_high_vector_L2_upper_by_p=tr,best_p=min(tr,key=tr.get),best_upper=min(tr.values()),graph_terms=ng))
 o=dict(scope='exact positive block merge full 514 high Fourier modes of frozen a high+mixed Hodge flux, excludes low Q r_b; true Gibbs norm upper only',source_sha256=sha(P/'a_full_orbit_blocks.cpp'),input_chunks=pins,orbit_representatives=26,covered_modes=514,merged_sparse_charge_keys=len(B),rows=out)
 (P/'A_FULL_MERGED_BOUND.json').write_text(json.dumps(o,indent=2)+'\n')
 print(json.dumps(o,indent=2))
