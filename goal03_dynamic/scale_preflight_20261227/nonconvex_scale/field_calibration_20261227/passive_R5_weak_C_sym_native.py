"""Native guarded full sym overlap Gaussian Poisson defect norms.
Exact input coefficient rational conversion, positive abs-mass error guard.
"""
from passive_R5_weak_C_sym_tensor import *
import subprocess,mpmath as mp
mp.mp.dps=60
from pathlib import Path
BASE=Path(__file__).parent
def sdec(v):return mp.nstr(mp.mpf(v.numerator)/v.denominator,28)
def native_norm(ctx,F,G):
 M,ex,K,m,s,S2,neg,*_=ctx
 k=len(next(iter(F)))
 # explicit conversion audit against rational input.
 from passive_R5_weak_C_sym_guarded import ld
 for v in s:ld(v)
 for v in F.values():ld(v)
 data=[f'{M.N} {M.R} {k} {G} {len(F)}']
 data+=[' '.join(map(str,[*map(int,w)]))+' '+sdec(v)for w,v in zip(M.keys,s)]
 data+=[' '.join(map(str,t))+' '+sdec(v)for t,v in F.items()]
 q=subprocess.run([str(BASE/'passive_R5_weak_C_sym_overlap')],input='\n'.join(data)+'\n',text=True,capture_output=True,check=True)
 z=q.stdout.splitlines();parts=z[-1].split();assert parts[0]=='FINAL'
 return iv.sqrt(I(parts[-1])/ii(prod(S2))),dict(total=parts[1],mass=parts[2],ops=int(parts[3]),out=z[:-1])
def main():
 assert toy()
 ctx=context();den=prod(ctx[5]);rows=[]
 for held in (0,1):
  for pair in range(3):
   P,_=build(ctx,held,pair);Q=wick(ctx,P);parts=defaultdict(lambda:I(0));mean=I(0);rec=[]
   for n in (2,4,6):
    f0,f1,R=residual_coeff(ctx,Q,n);a0,r0=native_norm(ctx,f0,3);a1,r1=native_norm(ctx,f1,2);parts[n+2]+=a0;parts[n]+=a1
    rhs=defaultdict(Fr)
    for t,z in R.items():
     if t:rhs[len(t)]+=z*z*prod(ctx[4][i]for i in t)*prod(factorial(v)for v in Counter(t).values())/den
    for k,v in rhs.items():parts[k]+=iv.sqrt(ii(v))
    mean+=ii(R.get((),0))/iv.sqrt(ii(den))
    rr=dict(n=n,guarded_r0_L2_upper=up(a0),guarded_r1_L2_upper=up(a1),audit_r0=r0,audit_r1=r1,other={str(k):up(ii(v))for k,v in rhs.items()})
    rec.append(rr);print(held,pair,n,up(a0),up(a1),flush=True)
   sigma=iv.sqrt(sum(v*v for v in parts.values()));mu=ii(Q.get((),0))/iv.sqrt(ii(den))-mean
   row=dict(held=held,pair=[2,4,5][pair],by_degree=rec,residual_sd_upper=up(sigma),actual_mean_interval=[lo(mu-I('1.428480474')*sigma),up(mu+I('1.428480474')*sigma)],corrected_mean_interval=[lo(mu),up(mu)])
   rows.append(row);print('TOTAL',row['pair'],row['actual_mean_interval'],row['residual_sd_upper'],flush=True);(HERE/'R5_PASSIVE_WEAK_C_POISSON_SYM_NATIVE.json').write_text(json.dumps(dict(scope='exact rational input, guarded native overlap-class norms and signed true density mean transfer; no physics acquisitions',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
