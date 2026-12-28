"""Joint C+.5 Stein-reduced flux cross. Input exact normal-order coefficient
tables from the cross agent, appended rank G convention: each distinct sorted
residual tuple has coefficient PER ORDERED permutation. Physical units
already included. Root C uses same Gaussian mass but its common camera scale
is explicitly rationally removed. No physical acquisitions."""
from passive_R5_weak_C_hodge_cross_exact import *
from math import isqrt
import sys
def get_c(ctx):
 P,_=build(ctx,0,0);Q=wick(ctx,P);den=prod(ctx[5])
 scale=Fr(isqrt(den.numerator),isqrt(den.denominator));assert scale*scale==den
 Rall=defaultdict(Fr);D=defaultdict(lambda:defaultdict(Fr))
 for n in (2,4,6):
  f0,f1,R=residual_coeff(ctx,Q,n)
  for G,F in ((3,f0),(2,f1)):
   N=n+2 if G==3 else n
   for t,z in F.items():D[N,G][t]-=z/scale
  for t,z in R.items():Rall[t]-=z/scale
 Rall[()]+=Q.get((),0)/scale
 for t,z in Rall.items():
  n=len(t)
  D[n,0][t]+=z*Fr(prod(factorial(w)for w in Counter(t).values()),factorial(n))
 return D
def read_s(path,D):
 j=json.loads(Path(path).read_text());SS=Fr(j['common_denominator_S']);count=0
 for b in j['components']:
  n,G=b['degree'],b['rank']
  for row in b['terms']:
   t=tuple(row[:-2]);assert len(t)==n-G and tuple(sorted(t))==t
   z=Fr(int(row[-2]),int(row[-1]))/SS
   D[n,G][t]+=z/2;count+=1
 assert D[0,0][()] # complete controlled mean
 return count
def evaluate(ctx,D,root):
 ctx=list(ctx);ctx[5]=[Fr(1)]*3;ctx=tuple(ctx);v=I(0);mean=I(0);records=[]
 for n in sorted({n for n,G in D}):
  comps=[(G,{t:z for t,z in F.items()if z})for (m,G),F in sorted(D.items())if m==n]
  comps=[(G,F)for G,F in comps if F];a=I(0);record=[]
  if n==0:
   for G,F in comps:assert G==0;mean+=ii(F.get((),0))
   continue
  for G,F in comps:
   if G:
    sd,audit=native_norm(ctx,F,G);val=sd*sd
   else:
    val=ii(sum(z*z*factorial(n)*Fr(factorial(n),prod(factorial(w)for w in Counter(t).values()))*prod(ctx[4][i]for i in t)for t,z in F.items()));audit=None
   a+=val;record.append(dict(rank=G,diag_upper=up(val),audit=audit))
  for i,(G,F) in enumerate(comps):
   for J,B in comps[i+1:]:
    # native overlap only supports max common residual tuple 6.
    c,meta=overlap(ctx,F,G,B,J,n);a+=2*c;record.append(dict(ranks=[G,J],cross_interval=[lo(c),up(c)],audit=meta))
  assert a.b>=0;v+=I([0,a.b]);records.append(dict(degree=n,variance_upper=up(a),terms=record));print(root,n,up(a),flush=True)
 sd=iv.sqrt(v);cv=I('.673630945581');return dict(root=root,mean_interval=[lo(mean),up(mean)],sd_upper=up(sd),joint_scalar_interval_before_parameter_bridge=[lo(mean-cv*sd),up(mean+cv*sd)],by_degree=records)
def run(paths):
 assert toy()
 ctx=context();rows=[]
 for root,path in enumerate(paths):
  D=get_c(ctx);n=read_s(path,D);print('S terms',root,n,flush=True)
  row=evaluate(ctx,D,root);print(row['joint_scalar_interval_before_parameter_bridge'],flush=True);rows.append(row)
  (HERE/'R5_KB_JOINT_SCALAR_OVERLAP.json').write_text(json.dumps(dict(scope='joint scalar only, separately pay parameter mismatch and Hodge projection radius; actual Stein scalar coefficient input',rows=rows),indent=2)+'\n')
if __name__=='__main__':run(sys.argv[1:])
