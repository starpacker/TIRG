from itertools import product,permutations
from math import factorial as fac,prod,nextafter,inf
from pathlib import Path
import json
from mpmath import iv
iv.dps=50
P=Path(__file__).parent
def U(x):return nextafter(float(x.b),inf)
def L(x):return nextafter(float(x.a),-inf)
def I(x):return iv.mpf(str(x))
def calc(i):
 J=json.loads((P/f'B{i}.json').read_text(),parse_float=str);Z={};v0=iv.mpf(0);v1=iv.mpf(0)
 for q in J['chaos']:
  n=q['degree'];v=I(q['variance_upper']);v0+=I(q['variance_lower']);v1+=v
  a=[v*v]+[I(k[1])for k in q['block_masses']]
  a+=a[1:][::-1]+[v*v];assert len(a)==n+1;Z[n]=a
 S=iv.mpf(0);gs=0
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
    c0=iv.sqrt(I(prod(fac(n)for n in G)))/prod(fac(e)for e in edge)
    B=min(iv.sqrt(iv.sqrt(Z[a][ab]*Z[b][ab]*Z[c][cd]*Z[d][cd])).b,iv.sqrt(iv.sqrt(Z[a][ac]*Z[c][ac]*Z[b][bd]*Z[d][bd])).b,iv.sqrt(iv.sqrt(Z[a][ad]*Z[d][ad]*Z[b][bc]*Z[c][bc])).b)
    S+=c0*B;gs+=1
 L4=iv.sqrt(iv.sqrt(S));out=dict(pair=[2,4,5][i],wick_graph_count=gs,mean_exact=0,Gaussian_L2_interval=[L(iv.sqrt(v0)),U(iv.sqrt(v1))],Gaussian_L4_upper=U(L4),Gibbs_L2_upper_via_density=U(L4*iv.sqrt(I('1.74372'))))
 return out
if __name__=='__main__':
 rows=[calc(i)for i in range(3)];print(rows)
 (P/'B_BOUND.json').write_text(json.dumps(dict(scope='actual projected R5 OU primal residual; all 48 orbit rotations before Wick; exact Gaussian mean, guarded L2 and fourth upper via minimum Wick diagram cut; Gibbs L2 upper loose, no scientific gate',rows=rows),indent=2)+'\n')
