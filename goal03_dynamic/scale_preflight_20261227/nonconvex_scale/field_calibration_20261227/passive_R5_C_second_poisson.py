"""Second generic Gaussian Poisson control, exact explicit degree2/4 defect
components only, leaving compact appended ranks unchanged. Actual C root
independent high-only; no physical samples."""
from passive_R5_KB_joint_scalar_overlap import *
def run():
 ctx=context();D=get_c(ctx)
 # D components physical units; convert explicit ordered to monomial
 Q2={}
 for n in (2,4):
  for t,z in D[n,0].items():
   if z:Q2[t]=z*Fr(factorial(n),prod(factorial(v)for v in Counter(t).values()))
  D[n,0].clear()
 # Native residual_coeff only uses covariance and source; ignores camera norm.
 ctx1=list(ctx);ctx1[5]=[Fr(1)]*3;ctx1=tuple(ctx1)
 for n in (2,4):
  f0,f1,R=residual_coeff(ctx1,Q2,n)
  for G,F in ((3,f0),(2,f1)):
   N=n+2 if G==3 else n
   for t,z in F.items():D[N,G][t]-=z
  for t,z in R.items():
   k=len(t);D[k,0][t]-=z*Fr(prod(factorial(v)for v in Counter(t).values()),factorial(k))
 row=evaluate(ctx1,D,0)
 row['secondary_poisson_source_gaussian']=moments(ctx1,Q2)
 (HERE/'R5_C_SECOND_POISSON.json').write_text(json.dumps(dict(scope='C alone second Poisson control, binary generator mismatch fee still separate',row=row),indent=2)+'\n');print(row['joint_scalar_interval_before_parameter_bridge'],flush=True)
if __name__=='__main__':run()
