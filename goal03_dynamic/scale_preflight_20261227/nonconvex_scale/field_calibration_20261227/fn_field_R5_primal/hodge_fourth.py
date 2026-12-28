"""Hilbert vector Gaussian fourth bound by auxiliary η matching and charge cuts."""
from pathlib import Path
from itertools import product
from math import factorial as fac,prod,nextafter,inf
from mpmath import iv
import json
P=Path(__file__).parent;iv.dps=50
def I(x):return iv.mpf(str(x))
def U(x):return nextafter(float(x.b),inf)
def graphs(Z):
 S=iv.mpf(0);ng=0
 for a,b,c,d in product(Z,repeat=4):
  for ab in range(min(a,b)+1):
   for ac in range(min(a-ab,c)+1):
    ad=a-ab-ac
    if ad>d:continue
    bc=(b+c-d+ad-ab-ac)//2
    if 2*bc!=b+c-d+ad-ab-ac or bc<0 or bc>b-ab or bc>c-ac:continue
    bd=b-ab-bc;cd=c-ac-bc
    if bd+cd!=d-ad:continue
    edge=[ab,ac,ad,bc,bd,cd];G=(a,b,c,d)
    weight=iv.sqrt(I(prod(fac(n)for n in G)))/prod(fac(e)for e in edge)
    # η matching fixed (1,2),(3,4). Summing all ordered degree tuples makes
    # three η matchings equal; E_eta <Z,eta>^4=3||Z||^4 cancels multiplicity.
    # h=1 cuts use complement source subset due total charge zero.
    A=iv.sqrt(iv.sqrt(Z[a][a-ab]*Z[b][b-ab]*Z[c][c-cd]*Z[d][d-cd]))
    B=iv.sqrt(iv.sqrt(Z[a][ac]*Z[c][ac]*Z[b][bd]*Z[d][bd]))
    C=iv.sqrt(iv.sqrt(Z[a][ad]*Z[d][ad]*Z[b][bc]*Z[c][bc]))
    S+=weight*min(A.b,B.b,C.b);ng+=1
 return S,ng
def toy():
 # Single scalar component Z=H2+H4, tensors 1D; charge contraction bounds exact.
 D={2:[I(4)]*3,4:[I(24**2)]*5};v,_=graphs(D)
 p={0:2,2:-5,4:1};q={0:1}
 for _ in range(4):
  z={}
  for a,x in q.items():
   for b,y in p.items():z[a+b]=z.get(a+b,0)+x*y
  q=z
 true=sum(c*fac(k)//(2**(k//2)*fac(k//2))for k,c in q.items())
 assert v.a<=true<=v.b;return true
def calc(i,D):
 j=json.loads((P/f'HODGE_BLOCK{i}.json').read_text(),parse_float=str);Z={q['degree']:[I(x)for x in q['source_cut_block_square_sum']]for q in j['chaos']};v=sum(I(q['variance_upper'])for q in j['chaos'])
 S,ng=graphs(Z);L2=iv.sqrt(v);L4=iv.sqrt(iv.sqrt(S));B=json.loads((P/'HODGE_RATE_BRIDGE.json').read_text(),parse_float=str)['rows'][i];bridge=I(B['Wdiff_Gibbs_L2_upper'])
 r={str(p):U(iv.sqrt(z)*iv.exp((1-I(2)/p)*iv.ln(L2)+I(2)/p*iv.ln(L4))+bridge)for p,z in D.items()}
 return dict(pair=[2,4,5][i],graph_terms=ng,Gaussian_vector_L2_upper=U(L2),Gaussian_vector_L4_upper=U(L4),actual_Gibbs_Hminus1_upper_by_p=r,best_p=min(r,key=r.get),best_Hminus1_upper=min(r.values()),rate_bridge_upper=B['Wdiff_Gibbs_L2_upper'])
if __name__=='__main__':
 D={2:I('1.205727436382'),3:I('2.200418316719'),4:I('1.532160859907'),6:I('1.995267486160'),8:I('2.778613830253')};rows=[calc(i,D)for i in range(3)]
 j=dict(scope='actual frozen R5 high Hodge vector norm L4 via auxiliary η and full source charge blocks; true Gibbs Hminus1, no gate',toy_exact_fourth=toy(),rows=rows)
 (P/'HODGE_FOURTH_BOUND.json').write_text(json.dumps(j,indent=2)+'\n');print(j)
