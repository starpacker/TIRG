from quartic_mixed_stationary_audit import *
from quartic_second_skew_conditional import Operator
from quartic_cross_generator import build,N,q
from math import factorial
from collections import Counter
def run():
    s,a,e,ell=build();h=defaultdict(float)
    for i,P in enumerate(s):
        for u,z in P.items():
            w=tuple(sorted(u+(N-1-i,)));h[w]+=z/len(w)
    op=Operator();R=defaultdict(float)
    for w,v in h.items():
        for u,z in op.act(1,w):R[u]+=z*v
    diff={w:R.get(w,0)+sum(q[k]for k in w)*ell.get(w,0) for w in R.keys()|ell.keys()}
    def wp(w):return np.prod([factorial(n)*G.v[k]**n for k,n in Counter(w).items()])
    dif=[h[w]*wp(w)-G.stationary(tuple(sorted(N-1-i for i in w)),1)for w in h]
    d=[]
    for k in range(N):
        z=dict(BC((k,),3));a=defaultdict(float)
        for j in [0,1]:
            for w,v in op.act(j,(k,)):a[w]+=v
        d.extend([a.get(w,0)-z.get(w,0)for w in a.keys()|z.keys()])
    out=dict(scope='auxiliary Gaussian generator stationary identities; repeated Wick contraction audit',ell_equation_max_error=float(max(abs(v)for v in diff.values())),ell_equation_nonconstant_max_error=float(max(abs(v)for w,v in diff.items()if w)),ell_equation_rhs_max=float(max(abs(v)for v in R.values())),rhs_constant=float(R.get((),0)),h_coefficient_max_error=float(max(abs(x)for x in dif)),h_size=len(h),BC_singleton_max_error=float(max(abs(v)for v in d)))
    (here/'quartic_mixed_generator_stationarity.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
