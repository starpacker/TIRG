"""Signed actual Gibbs cross interval via mixed Wick variance and exact mean."""
from hodge_fourth import *
def mixed_var(A,B):
 S=iv.mpf(0);ng=0
 for a,b,c,d in product(A,B,A,B):
  for ab in range(min(a,b)+1):
   for ac in range(min(a-ab,c)+1):
    ad=a-ab-ac
    if ad>d:continue
    bc=(b+c-d+ad-ab-ac)//2
    if 2*bc!=b+c-d+ad-ab-ac or bc<0 or bc>b-ab or bc>c-ac:continue
    bd=b-ab-bc;cd=c-ac-bc
    if bd+cd!=d-ad:continue
    # No source edges crossing AB/CD: exactly E(Q)^2, removed.
    if ac==ad==bc==bd==0:continue
    edge=[ab,ac,ad,bc,bd,cd];G=(a,b,c,d)
    weight=iv.sqrt(I(prod(fac(n)for n in G)))/prod(fac(e)for e in edge)
    x=iv.sqrt(iv.sqrt(A[a][a-ab]*B[b][b-ab]*A[c][c-cd]*B[d][d-cd]))
    y=iv.sqrt(iv.sqrt(A[a][ac]*A[c][ac]*B[b][bd]*B[d][bd]))
    z=iv.sqrt(iv.sqrt(A[a][ad]*B[d][ad]*B[b][bc]*A[c][bc]))
    S+=weight*min(x.b,y.b,z.b);ng+=1
 return S,ng
def lower(x):return nextafter(float(x.a),-inf)
def toZ(j):return {q['degree']:[I(x)for x in q['source_cut_block_square_sum']]for q in j['chaos']}
def calc():
 A=json.loads((P/'A_RESTRICTED_BLOCKS.json').read_text(),parse_float=str)['rows'];B=[json.loads((P/f'HODGE_BLOCK{i}.json').read_text(),parse_float=str)for i in range(3)];bridge=json.loads((P/'HODGE_RATE_BRIDGE.json').read_text(),parse_float=str)['rows']
 D={2:I('1.205727436382'),4:I('1.532160859907'),6:I('1.995267486160'),8:I('2.778613830253')};cv=I('.673630945581');out=[]
 for j,ar in enumerate(A):
  az=toZ(ar);a2=iv.sqrt(sum(I(q['variance_upper'])for q in ar['chaos']));a4=iv.sqrt(iv.sqrt(graphs(az)[0]));an=min(U(iv.sqrt(v)*iv.exp((1-I(2)/p)*iv.ln(a2)+I(2)/p*iv.ln(a4)))for p,v in D.items())
  for i,br in enumerate(B):
   bz=toZ(br);var,ng=mixed_var(az,bz);sd=iv.sqrt(var)
   b2=iv.sqrt(sum(I(q['variance_upper'])for q in br['chaos']));b4=iv.sqrt(iv.sqrt(graphs(bz)[0]))
   # Alternate Cauchy fourth bound on product variance, if stronger.
   cross=json.loads((P/f'HODGE_CROSS_{i}_{j}.json').read_text(),parse_float=str)
   terms=cross['high_mean_by_degree']+cross['mix_mean_by_degree'];mean=sum(I(t[1])for t in terms);amass=sum(I(t[2])for t in terms);err=I('1e-8')*amass
   minabs=max(iv.mpf(0),min(abs((mean-err).a),abs((mean+err).b))) if not (mean-err).a<=0<=(mean+err).b else iv.mpf(0)
   sd=min(sd.b,iv.sqrt(max(iv.mpf(0),(a4*a4*b4*b4-minabs*minabs).b)).b)
   # Tiny rate bridge for actual covariance inner product, true Gibbs Cauchy.
   e=I(an)*I(bridge[i]['Wdiff_Gibbs_L2_upper']);radius=cv*sd+err+e
   out.append(dict(root=j,pair=[2,4,5][i],Gaussian_mean_interval=[lower(mean-err),U(mean+err)],Gaussian_SD_upper=U(sd),mixed_graph_terms=ng,restricted_a_Gaussian_L2_upper=U(a2),restricted_a_Gaussian_L4_upper=U(a4),restricted_a_Gibbs_L2_upper=an,actual_Gibbs_cross_interval=[lower(mean-radius),U(mean+radius)],bridge_abs=U(e)))
 return out
def toy_mixed():
 # One-dimensional scalar A=H2, B=H4. Exact mean0, graph variance = E H2²H4².
 A={2:[I(4)]*3};B={4:[I(576)]*5};v,_=mixed_var(A,B)
 p={0:-1,2:1};q={0:3,2:-6,4:1};z={0:1}
 for w in (p,q,p,q):
  h={}
  for a,x in z.items():
   for b,y in w.items():h[a+b]=h.get(a+b,0)+x*y
  z=h
 true=sum(c*fac(k)//(2**(k//2)*fac(k//2))for k,c in z.items())
 assert v.a<=true<=v.b;return true
if __name__=='__main__':
 j=dict(scope='signed actual Gibbs cross Gram interval between fixed a physical Hodge flux and b Hodge flux (same δ=−div), a low absent exactly; Gaussian signed mean and mixed graph variance, density CV transfer; not full inverse matrix or gate',toy=toy_mixed(),rows=calc())
 (P/'HODGE_CROSS_BOUND.json').write_text(json.dumps(j,indent=2)+'\n');print(json.dumps(j,indent=2))
